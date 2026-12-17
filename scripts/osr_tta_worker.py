"""osr_tta_worker — DECIMER reads of one image under several harmless transforms, in ONE model load.

Runs in the quarantined DECIMER venv (TensorFlow; no RDKit there), called by img2smi.py, which does
the voting with RDKit. The image never leaves the host. Prints ONE JSON line on stdout:
  {"ok": true, "reads": [{"variant": "orig", "smiles": "...", "conf": [[token, p], ...]}, ...]}
or {"ok": false, "error": "..."} (flag-not-fabricate: a failed variant is reported, never invented).

Variants (each keeps the drawing's meaning, so each read is an independent opinion on the same structure):
  orig        the image as given (the normal single read)
  hand        the same image through DECIMER's hand-drawn model (a second model, not a transform)
  rotN        rotated by N degrees (bicubic, canvas grown, white fill); a wedge rotated in the plane
              still means the same configuration
  sN          rescaled to N % before DECIMER's own resize (changes how strokes are resampled)
  dil         strokes thickened by one pixel (3x3 minimum filter)
  flipH/flipV mirrored: the read is the ENANTIOMER and must be un-mirrored by the caller (all @ <-> @@)

Usage: python osr_tta_worker.py <image> --variants orig,hand,rot4,rot-4 [--min-centres 4]
  --min-centres N  after the first (plain) read, stop unless it marks at least N tetrahedral centres
                   (counted on the SMILES text: bracket atoms carrying '@'); the result then says
                   "gated": true and holds the plain read only. Saves the extra reads where the
                   measurement found nothing to vote on.
The worker stops between reads if its parent process has gone (it must not outlive img2smi).
"""
import json
import os
import re
import sys

_CHIRAL_ATOM = re.compile(r"\[[^\]]*@[^\]]*\]")


def marked_centres(smiles):
    """Number of bracket atoms with a tetrahedral mark ('@' or '@@') in a SMILES string."""
    return len(_CHIRAL_ATOM.findall(smiles or ""))


def transform(im, v):
    from PIL import Image, ImageFilter, ImageOps
    if v in ("orig", "hand"):
        return im
    if v.startswith("rot"):
        return im.rotate(float(v[3:]), resample=Image.BICUBIC, expand=True, fillcolor=(255, 255, 255))
    if v.startswith("s") and v[1:].isdigit():
        f = float(v[1:]) / 100.0
        return im.resize((max(8, int(im.width * f)), max(8, int(im.height * f))), Image.LANCZOS)
    if v == "dil":
        return im.filter(ImageFilter.MinFilter(3))
    if v == "flipH":
        return ImageOps.mirror(im)
    if v == "flipV":
        return ImageOps.flip(im)
    raise ValueError(f"unknown variant {v!r}")


def main(argv):
    try:
        args = list(argv)
        variants = ["orig"]
        if "--variants" in args:
            k = args.index("--variants")
            variants = [x for x in args[k + 1].split(",") if x]
            del args[k:k + 2]
        min_centres = 0
        if "--min-centres" in args:
            k = args.index("--min-centres")
            min_centres = int(args[k + 1])
            del args[k:k + 2]
        img = [a for a in args if not a.startswith("--")][0]
        import numpy as np
        from PIL import Image
        for v in variants:                      # refuse an unknown variant before the slow model load
            transform(Image.new("RGB", (4, 4), (255, 255, 255)), v)
        rgba = Image.open(img).convert("RGBA")
        bg = Image.new("RGBA", rgba.size, (255, 255, 255, 255))
        base = Image.alpha_composite(bg, rgba).convert("RGB")
        from DECIMER import predict_SMILES
        reads = []
        parent = os.getppid()
        gated = False
        for n, v in enumerate(variants):
            if os.getppid() != parent:          # the caller is gone: stop, do not keep reading
                return
            if n == 1 and min_centres and marked_centres(reads[0].get("smiles", "")) < min_centres:
                gated = True
                break
            try:
                smi, conf = predict_SMILES(np.asarray(transform(base, v)), confidence=True,
                                           hand_drawn=(v == "hand"))
                if not isinstance(smi, str):
                    smi = smi[0]
                reads.append({"variant": v, "smiles": smi, "conf": [[t, float(c)] for t, c in conf]})
            except Exception as e:  # noqa: BLE001 - report, never fabricate
                reads.append({"variant": v, "smiles": "", "error": f"{type(e).__name__}: {e}"})
        print(json.dumps({"ok": True, "reads": reads, "gated": gated}))
    except Exception as e:  # noqa: BLE001
        print(json.dumps({"ok": False, "error": f"{type(e).__name__}: {e}"}))


if __name__ == "__main__":
    main(sys.argv[1:])

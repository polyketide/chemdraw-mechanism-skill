#!/usr/bin/env python3
"""name2smiles -- a compound NAME -> SMILES + InChIKey + where it came from, or a refusal that says why.

WHY (v45 corpus, 2026-12-12). Of 1,782 textbook index names sent to PubChem by a throwaway script, 402 were
refused with HTTP 503 (a four-thread burst) and 117 were "not found"; and among the 1,263 that DID resolve,
the script had silently accepted wrong structures: "Farnesyl diphosphate (FPP)" became barnidipine (the full
string with its parenthesis matched a depositor synonym), "Docosahexaenoic acid (DHA)" became a sugar acid
(the abbreviation was queried and believed), class names ("Ginsenosides", "Ubiquinones") became one member.
A drawing made from such a SMILES reads back as that SMILES and passes every identity check downstream; the
error lives in the name lookup, so the lookup has to be the careful part.

WHAT IT DOES
  * Rewrites typography a PDF index leaves behind and PubChem does not match: Greek letters written out
    ("β-Pinene" -> "beta-Pinene"; PubChem answers 404 to the Greek form, measured), en dash / minus / prime /
    ligatures / soft hyphen, a stray space before a hyphen ("ent -Kaurene"), a trailing footnote mark or
    compound number "(12)". Every rewrite is listed in the result ("how").
  * Splits "Name (synonym)": the name is queried WITHOUT the parenthesis (the full string once matched
    barnidipine). A word synonym is queried too and must agree with the name (same InChIKey; same skeleton
    with other stereo = warning; another skeleton = CONFLICT, nothing returned). An abbreviation in
    parentheses ("FPP", "DHA", "SAM") is never queried: abbreviations are where PubChem's depositor
    synonyms collide. A descriptive parenthesis ("sterol glycoside") is ignored. Stereo descriptors written
    with a hyphen ("(+)-Catechin", "(2S,3R)-...") are part of the name and are not split.
  * Refuses before any request: class names (a plural last word: "Cardenolides", "Ginkgolic acids"),
    enzyme names (-ase), process words ("biosynthesis", "degradation", "adduct"), fragments an index
    extraction leaves ("7-phosphate)", "D- and L-", "(DMAPP)", "487*").
  * Refuses after the answer: several PubChem records with different InChIKeys for one name (AMBIGUOUS:
    candidates listed, none chosen; records sharing one InChIKey are one answer), a source SMILES RDKit
    cannot parse, a synonym or the local NP Atlas naming another skeleton (CONFLICT).
  * Reports, does not refuse: stereo the source left undefined (count), the source InChIKey differing
    from the one RDKit computes from the source SMILES, a multi-component record, an abbreviation that is
    the entry's own name ("MDMA").
  * No spelling correction, no fuzzy match, no autocomplete: a misspelt name stays not found.

SOURCES, in order: the cache (answers PubChem gave before), PubChem PUG REST (name -> properties, POST;
ONLY with --online), then -- only when PubChem has nothing under any spelling -- an optional local NP Atlas
SQLite (exact, case-insensitive name; opened read-only). NP Atlas also cross-checks a PubChem answer when it
holds the name. An answer resting on NP Atlas alone is said to be single-source.

NETWORK AND PRIVACY. NO NETWORK BY DEFAULT (v46): without --online only the cache and a local NP Atlas are
read, and nothing leaves this machine. --online sends the compound NAME to pubchem.ncbi.nlm.nih.gov (the only
host this script ever contacts); it must NEVER be used for an unpublished compound -- its name, code or
abbreviation would leave the machine. This is the one script of the skill that can talk to a network at all.
With --online, requests are single-threaded, at least
1.2 s apart (a smaller --interval is raised to 1.2), with exponential back-off on 503/429/timeouts
(2, 4, 8 ... 64 s, honouring Retry-After), a generic User-Agent and no personal data. A batch stops after
three names in a row stayed unavailable (rerun later: the cache keeps every answer already given).
Answers (found / not found) are cached in ~/.cache/chem-structure-studio/name2smiles-pubchem.json
(outside the repository; $CHEM_NAME2SMILES_CACHE or --cache to move it); a 503 is never cached; a
"not found" expires after 30 days.

USAGE
    name2smiles.py "Rapamycin"                                        # cache + NP Atlas only (no network)
    name2smiles.py --online "beta-Pinene" "S-Adenosylmethionine (SAM)"   # PUBLISHED names only: sent to PubChem
    name2smiles.py --online --batch names.txt --out resolved.json     # one name per line, or a JSON list
    name2smiles.py --npatlas /path/npatlas.sqlite "Ivermectin"        # or $CHEM_NPATLAS_DB
    name2smiles.py --selftest                                         # offline, canned PubChem answers
Exit: 0 every name resolved; 1 at least one not resolved; 3 batch stopped (PubChem unavailable); 2 usage.

RESULT (one dict per name)
    status       resolved | not_found | ambiguous | conflict | refused | unavailable | error
    smiles       the source's SMILES, unchanged (only when resolved)
    inchikey     the source's InChIKey; inchikey_rdkit = RDKit's from that SMILES (a mismatch is a warning)
    source       pubchem | pubchem-cache | npatlas      id: CID or NPAID      title: the source's name
    query, how   the exact string that resolved and the rewrites that produced it
    tried        every query sent or looked up, with its outcome
    candidates   for ambiguous / conflict: each structure with its id, SMILES and InChIKey
    ambiguity    for ambiguous: "stereo" (one skeleton, records differ in stereo -- often one record
                 left flat) or "skeleton"; nothing is chosen either way: pick by id
    reason       for refused / not_found / unavailable / error
    undefined_stereo, warnings
    warnings also carry (v46): the record's own title when it is not the name asked (PubChem files a name
    under a record of another title -- 'beta-Phenylalanine' came back as L-phenylalanine, 'Clavam' as penam,
    'Erythroascorbic acid' as erythorbic acid, all 'resolved'); a CHECK when a Greek locant or a ring-heteroatom
    stem of the name is missing from that title; a single-source answer (NP Atlas alone); a charged record for
    a name with no ion word.
"""
from __future__ import annotations

import argparse
import datetime
import json
import os
import re
import shutil
import socket
import sqlite3
import sys
import tempfile
import time
import unicodedata
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

PUG_NAME_URL = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/property/"
                "SMILES,InChIKey,MolecularFormula,Title/JSON")
USER_AGENT = "chem-structure-studio-name2smiles/1.0 (single-thread structure-drawing client)"
MIN_INTERVAL_S = 1.2          # floor between two requests; a smaller value is raised to this
BACKOFF_BASE_S = 2.0          # 2, 4, 8, 16, 32, 64 s
BACKOFF_TRIES = 6
BACKOFF_CAP_S = 120.0
NOT_FOUND_TTL_DAYS = 30
BATCH_STOP_AFTER = 3          # consecutive names left unavailable
DEFAULT_CACHE = Path.home() / ".cache" / "chem-structure-studio" / "name2smiles-pubchem.json"
TRANSIENT = {0, 429, 502, 503, 504}   # 0 = no HTTP answer at all (timeout, connection refused)

GREEK = {
    "α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta", "ε": "epsilon", "ϵ": "epsilon", "ζ": "zeta",
    "η": "eta", "θ": "theta", "ϑ": "theta", "ι": "iota", "κ": "kappa", "λ": "lambda", "μ": "mu", "µ": "mu",
    "ν": "nu", "ξ": "xi", "ο": "omicron", "π": "pi", "ρ": "rho", "σ": "sigma", "ς": "sigma", "τ": "tau",
    "υ": "upsilon", "φ": "phi", "ϕ": "phi", "χ": "chi", "ψ": "psi", "ω": "omega",
    "Α": "alpha", "Β": "beta", "Γ": "gamma", "Δ": "delta", "Ε": "epsilon", "Ζ": "zeta", "Η": "eta",
    "Θ": "theta", "Ι": "iota", "Κ": "kappa", "Λ": "lambda", "Μ": "mu", "Ν": "nu", "Ξ": "xi", "Ο": "omicron",
    "Π": "pi", "Ρ": "rho", "Σ": "sigma", "Τ": "tau", "Υ": "upsilon", "Φ": "phi", "Χ": "chi", "Ψ": "psi",
    "Ω": "omega",
}
_TYPO = {
    # written as escapes on purpose: several of these are invisible or look like their ASCII twin
    **{c: "-" for c in "\u2010\u2011\u2012\u2013\u2014\u2015\u2212\u2043\ufe63\uff0d"},   # hyphens, dashes, minus
    "\u2032": "'", "\u2033": "''", "\u2034": "'''", "\u2019": "'", "\u2018": "'", "\u02b9": "'", "\u00b4": "'",  # primes
    **{c: " " for c in "\u00a0\u2002\u2003\u2007\u2009\u200a\u202f\u3000"},   # no-break, en, em, thin ... spaces
    **{c: "" for c in "\u00ad\u200b\u200c\u200d\ufeff"},   # soft hyphen, zero-width characters, BOM
    "\ufb00": "ff", "\ufb01": "fi", "\ufb02": "fl", "\ufb03": "ffi", "\ufb04": "ffl", "\ufb05": "st", "\ufb06": "st",
    # v46: the full-width ASCII block (a Japanese / Chinese input method): brackets around FPP, an L-Dopa
    **{chr(c): chr(c - 0xFEE0) for c in range(0xFF01, 0xFF5F) if chr(c) != "\uff0d"},
    **{chr(0x2080 + i): str(i) for i in range(10)},
    "⁰": "0", "¹": "1", "²": "2", "³": "3",
    **{chr(0x2074 + i): str(4 + i) for i in range(6)},
}
_PROCESS_WORDS = re.compile(r"\b(biosynthes[ie]s|pathways?|formation|degradation|processing|adducts?|bridges?)\b", re.I)
_CLASS_WORDS = re.compile(r"\b(glycosides?|alkaloids?|steroids?|sterols?|terpenes?|terpenoids?|esters?|salts?|"
                          r"derivatives?|analogues?|analogs?|metabolites?|isomers?|mixtures?|compounds?|"
                          r"precursors?|intermediates?|class|family|type)\b", re.I)
_NOT_PLURAL_ENDINGS = ("ss", "us", "is", "os", "ys", "as")
_STEREO_PAREN = re.compile(r"^(?:[+\-±]|\+/-|-/\+|rac|meso|cis|trans|syn|anti|ent|[DL]|DL|"
                           r"(?:\d+[a-z]?'*)?[RSEZrs](?:\s*,\s*(?:\d+[a-z]?'*)?[RSEZrs])*)$")


# ---------------------------------------------------------------------------------------------------------
# names
# ---------------------------------------------------------------------------------------------------------
def normalize_typography(s: str) -> tuple[str, list[str]]:
    """PDF/print typography -> what PubChem matches. Greek letters are left alone (see transliterate)."""
    notes = []
    t = unicodedata.normalize("NFC", str(s or ""))
    t2 = "".join(_TYPO.get(c, c) for c in t)
    if t2 != t:
        notes.append("typography normalised")
    t = re.sub(r"\s+", " ", t2).strip()
    t2 = re.sub(r"(?<=\S) +-(?=\S)", "-", t)               # "ent -Kaurene", "4' -O-Methyl..."
    t2 = re.sub(r"\(\s+", "(", t2)
    t2 = re.sub(r"\s+\)", ")", t2)                        # "(vitamin B3 )"
    if t2 != t:
        notes.append("spacing normalised")
    return t2, notes


def transliterate_greek(s: str) -> str:
    return "".join(GREEK.get(c, c) for c in s)


def _last_word(s: str) -> str:
    w = re.findall(r"[A-Za-z]+", s)
    return w[-1] if w else ""


def _is_plural_class(s: str) -> bool:
    w = _last_word(s)
    return len(w) >= 5 and w.endswith("s") and not w.lower().endswith(_NOT_PLURAL_ENDINGS)


def _paren_kind(text: str) -> str:
    """abbreviation | description | name -- what a parenthesis after a name is."""
    t = text.strip()
    if not t:
        return "description"
    if " " not in t and not re.search(r"[a-z]{2}", t):
        return "abbreviation"                                    # FPP, PGE1, 5-HT, LH-RH, PGF2α, FK506
    if _CLASS_WORDS.search(t) or len(t.split()) >= 4 or _is_plural_class(t):
        return "description"                                     # "sterol glycoside"
    return "name"                                                # sirolimus, vitamin H, ecstasy


def split_name(raw: str) -> dict:
    """Parse an index-style name. Returns {base, synonyms: [(text, kind)], refused, notes}."""
    s, notes = normalize_typography(raw)
    out = {"raw": raw, "base": None, "synonyms": [], "refused": None, "notes": notes}
    s2 = re.sub(r"[*†‡§¶]+$", "", s).strip()
    if s2 != s:
        notes.append("footnote mark removed")
        s = s2
    if not re.search(r"[A-Za-z]", transliterate_greek(s)):
        out["refused"] = "no letters: not a name"
        return out
    s2 = re.sub(r"\s*\(\s*\d+[a-z]?\s*\)\s*$", "", s)
    if s2 != s:
        notes.append("trailing compound number removed")
        s = s2
    whole = re.fullmatch(r"\(([^()]*)\)", s)
    if whole and not _STEREO_PAREN.match(whole.group(1).strip()):
        content = whole.group(1).strip()
        kind = _paren_kind(content)
        if kind != "name":
            out["refused"] = f"fragment: only a parenthesis holding {'an abbreviation' if kind == 'abbreviation' else 'a description'}"
            return out
        notes.append("the entry is only a parenthesis; its content used as the name")
        s = content
    else:
        m = re.match(r"^(.*?\S)\s+\(([^()]*)\)?\s*$", s)
        if not m:
            # v46: 'Name(ABBR)' with no space (a full-width bracket normalised, or typed so): split only when the
            # parenthesis is an abbreviation that follows a letter -- '3(2H)' or '(+)-' stay part of the name
            m2 = re.match(r"^(.*?[A-Za-z])\(([^()]*)\)\s*$", s)
            if m2 and re.search(r"[A-Za-z]", m2.group(2)) and _paren_kind(m2.group(2)) == "abbreviation":
                m = m2
                notes.append("parenthesis without a space read as a synonym")
        if m and s.count("(") == s.count(")") + (0 if s.endswith(")") else 1) and not _STEREO_PAREN.match(m.group(2).strip()):
            if not s.endswith(")"):
                notes.append("unclosed parenthesis read as a synonym")
            s, syn = m.group(1).strip(), m.group(2).strip()
            if syn:
                out["synonyms"].append((syn, _paren_kind(syn)))
    if s.count("(") != s.count(")"):
        out["refused"] = "fragment: unbalanced parenthesis"
        return out
    if s.endswith("-") or re.search(r"-\s+(and|or)\s", s):
        out["refused"] = "fragment: dangling hyphen"
        return out
    if _PROCESS_WORDS.search(s):
        out["refused"] = "a process or description, not a compound name"
        return out
    if _is_plural_class(s):
        out["refused"] = "class name (plural): no single structure"
        return out
    lw = _last_word(s)
    if len(lw) >= 6 and lw.lower().endswith("ase"):
        out["refused"] = "enzyme name, not a compound"
        return out
    out["base"] = s
    return out


def variants(text: str) -> list[tuple[str, list[str]]]:
    """Queries for one name, most likely first: Greek written out, then as given."""
    out = []
    g = transliterate_greek(text)
    if g != text:
        out.append((g, ["Greek letters written out"]))
    out.append((text, []))
    seen, uniq = set(), []
    for q, how in out:
        if q.casefold() not in seen:
            seen.add(q.casefold())
            uniq.append((q, how))
    return uniq


# ---------------------------------------------------------------------------------------------------------
# chemistry facts about a source record (RDKit, optional)
# ---------------------------------------------------------------------------------------------------------
_GREEK_WORDS = ("alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "theta", "iota", "kappa", "lambda",
                "mu", "nu", "xi", "omicron", "pi", "rho", "sigma", "tau", "upsilon", "phi", "chi", "psi", "omega")
_HETERO_STEMS = ("oxa", "thia", "aza", "phospha", "sila", "bora", "selena")
_ION_WORDS = re.compile(r"(?i)\b(ion|ium|ide|ate|cation|anion|zwitterion|salt|chloride|bromide|iodide|sodium|"
                        r"potassium|calcium|magnesium|lithium)\b|ium\b|ate\b")


def _norm_title(t):
    return re.sub(r"[^a-z0-9]", "", transliterate_greek(normalize_typography(t or "")[0]).casefold())


def title_warnings(asked, title):
    """v46 (names verifier): warnings when the record's own title is not any of the names `asked`. PubChem files
    a name under a record whose title may be another compound: 3 of 372 'resolved' answers were wrong that way
    (beta-phenylalanine -> L-phenylalanine, clavam -> penam, erythroascorbic acid -> erythorbic acid) and
    102 titles differed harmlessly (synonyms). A plain difference is said; a Greek locant or ring-heteroatom
    stem of the name that the title lacks is a CHECK."""
    if not title:
        return []
    nt = _norm_title(title)
    if any(_norm_title(a) == nt for a in asked if a):
        return []
    out = [f"the record's title is {title!r}, not the name asked: check that it is the compound meant"]
    words_t = set(re.findall(r"[a-z]+", transliterate_greek(normalize_typography(title)[0]).casefold()))
    for a in asked[:1]:
        words_a = re.findall(r"[a-z]+", transliterate_greek(normalize_typography(a)[0]).casefold())
        lost = [w for w in words_a if w in _GREEK_WORDS and w not in words_t]
        lost += [st for st in _HETERO_STEMS if any(st in w for w in words_a) and not any(st in w for w in words_t)]
        if lost:
            out.append(f"CHECK: {', '.join(repr(x) for x in lost)} of the name is not in the record's title "
                       f"{title!r} -- possibly another compound")
    return out


def _rdkit_facts(smiles: str) -> dict:
    try:
        from rdkit import Chem, RDLogger
    except Exception:
        return {"parsed": None, "inchikey": None, "undefined_stereo": None}
    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles or "")
    if mol is None:
        return {"parsed": False, "inchikey": None, "undefined_stereo": None}
    undefined = 0
    try:
        for si in Chem.FindPotentialStereo(mol):
            if si.specified != Chem.StereoSpecified.Specified:
                undefined += 1
    except Exception:
        undefined = None
    try:
        ik = Chem.MolToInchiKey(mol) or None
    except Exception:
        ik = None
    return {"parsed": True, "inchikey": ik, "undefined_stereo": undefined, "charge": Chem.GetFormalCharge(mol)}


def _skeleton(ik: str | None) -> str | None:
    return ik.split("-")[0] if ik and "-" in ik else None


def _group(records: list[dict]) -> list[dict]:
    """Records -> one entry per distinct InChIKey (the lowest id first)."""
    groups: dict[str, dict] = {}
    def order(r):
        i = r.get("id")
        return (0, i, "") if isinstance(i, int) else (1, 0, str(i))
    for r in sorted(records, key=order):
        k = r.get("inchikey") or ("smiles:" + (r.get("smiles") or ""))
        if k not in groups:
            groups[k] = dict(r, other_ids=[])
        else:
            groups[k]["other_ids"].append(r.get("id"))
    return list(groups.values())


# ---------------------------------------------------------------------------------------------------------
# network
# ---------------------------------------------------------------------------------------------------------
def build_request(query: str) -> urllib.request.Request:
    data = urllib.parse.urlencode({"name": query}).encode("utf-8")
    return urllib.request.Request(PUG_NAME_URL, data=data, method="POST",
                                  headers={"User-Agent": USER_AGENT, "Accept": "application/json",
                                           "Content-Type": "application/x-www-form-urlencoded"})


def http_transport(query: str, timeout: float = 30.0) -> tuple[int, dict, bytes]:
    req = build_request(query)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status, dict(r.headers), r.read()
    except urllib.error.HTTPError as e:
        try:
            body = e.read()
        except Exception:
            body = b""
        return e.code, dict(e.headers or {}), body
    except (urllib.error.URLError, socket.timeout, TimeoutError, ConnectionError, OSError) as e:
        return 0, {}, f"{type(e).__name__}: {e}".encode()


def _throttle_penalty(headers: dict) -> float:
    """PubChem's X-Throttling-Control: Yellow -> slow down a little, Red/Black -> wait."""
    h = ""
    for k, v in (headers or {}).items():
        if k.lower() == "x-throttling-control":
            h = str(v)
    if re.search(r"\b(Red|Black)\b", h):
        return 30.0
    if re.search(r"\bYellow\b", h):
        return 3.0
    return 0.0


def _retry_after(headers: dict) -> float:
    for k, v in (headers or {}).items():
        if k.lower() == "retry-after":
            try:
                return float(v)
            except (TypeError, ValueError):
                return 0.0
    return 0.0


def _parse_pubchem(body: bytes) -> list[dict]:
    payload = json.loads(body.decode("utf-8"))
    recs = []
    for p in payload.get("PropertyTable", {}).get("Properties", []):
        smi = p.get("SMILES") or p.get("IsomericSMILES") or ""
        if not smi:
            continue
        recs.append({"id": p.get("CID"), "smiles": smi, "inchikey": p.get("InChIKey"),
                     "formula": p.get("MolecularFormula"), "title": p.get("Title")})
    return recs


# ---------------------------------------------------------------------------------------------------------
# the resolver
# ---------------------------------------------------------------------------------------------------------
class Resolver:
    def __init__(self, cache_path=None, npatlas=None, offline=True, refresh=False,
                 min_interval=MIN_INTERVAL_S, transport=None, sleep=None, clock=None, log=None):
        env_cache = os.environ.get("CHEM_NAME2SMILES_CACHE")
        self.cache_path = Path(cache_path or env_cache or DEFAULT_CACHE).expanduser()
        self.npatlas = npatlas or os.environ.get("CHEM_NPATLAS_DB") or None
        self.offline = offline
        self.refresh = refresh
        self.interval = max(float(min_interval), MIN_INTERVAL_S)
        self.transport = transport or http_transport
        self.sleep = sleep or time.sleep
        self.clock = clock or time.monotonic
        self.log = log or (lambda msg: None)
        self._last = None
        self._penalty = 0.0
        self._cache = self._load_cache()
        self.requests = 0

    # -- cache ------------------------------------------------------------------------------------------
    def _load_cache(self) -> dict:
        try:
            with open(self.cache_path, encoding="utf-8") as fh:
                d = json.load(fh)
            return d.get("entries", {}) if isinstance(d, dict) else {}
        except (OSError, ValueError):
            return {}

    def _save_cache(self, key: str, entry: dict) -> None:
        self._cache[key] = entry
        self.cache_path.parent.mkdir(parents=True, exist_ok=True)
        merged = self._load_cache()                 # another process may have added entries meanwhile
        merged.update({key: entry})
        for k, v in self._cache.items():
            merged.setdefault(k, v)
        doc = {"format": "chem-structure-studio name2smiles cache v1",
               "service": PUG_NAME_URL, "entries": merged}
        fd, tmp = tempfile.mkstemp(prefix=".name2smiles-", dir=str(self.cache_path.parent))
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump(doc, fh, ensure_ascii=False)
        os.replace(tmp, self.cache_path)

    def _cached(self, key: str):
        e = self._cache.get(key)
        if not e or self.refresh:
            return None
        if e.get("status") == "not_found":
            try:
                t = datetime.datetime.fromisoformat(e.get("t"))
                if (datetime.datetime.now(datetime.timezone.utc) - t).days > NOT_FOUND_TTL_DAYS:
                    return None
            except (TypeError, ValueError):
                return None
        return e

    # -- one PubChem question -----------------------------------------------------------------------------
    def pubchem(self, query: str) -> dict:
        key = query.casefold()
        e = self._cached(key)
        if e is not None:
            return dict(e, from_cache=True)
        if self.offline:
            return {"status": "offline", "records": []}
        attempt = 0
        while True:
            if self._last is not None:
                gap = self._last + self.interval + self._penalty - self.clock()
                if gap > 0:
                    self.sleep(gap)
            self._penalty = 0.0
            status, headers, body = self.transport(query)
            self.requests += 1
            self._last = self.clock()
            self._penalty = _throttle_penalty(headers)
            now = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
            if status == 200:
                try:
                    recs = _parse_pubchem(body)
                except (ValueError, AttributeError) as ex:
                    return {"status": "error", "records": [], "http": 200, "reason": f"unreadable answer: {ex}"}
                entry = {"status": "ok" if recs else "not_found", "records": recs, "http": 200, "t": now}
                self._save_cache(key, entry)
                return entry
            if status in (404, 400):
                entry = {"status": "not_found", "records": [], "http": status, "t": now}
                self._save_cache(key, entry)
                return entry
            if status in TRANSIENT:
                if attempt >= BACKOFF_TRIES:
                    return {"status": "unavailable", "records": [], "http": status,
                            "reason": f"PubChem answered {status or 'nothing'} {attempt + 1} times; not cached"}
                delay = min(BACKOFF_CAP_S, max(BACKOFF_BASE_S * 2 ** attempt, _retry_after(headers)))
                self.log(f"PubChem {status or 'no answer'} on {query!r}: waiting {delay:.0f} s")
                self.sleep(delay)                   # >= 2 s, so the 1.2 s spacing is already kept
                attempt += 1
                continue
            return {"status": "error", "records": [], "http": status, "reason": f"HTTP {status}"}

    # -- NP Atlas (local, read-only) ----------------------------------------------------------------------
    def npatlas_lookup(self, text: str):
        if not self.npatlas:
            return None
        p = Path(self.npatlas).expanduser()
        if not p.is_file():
            return {"status": "error", "reason": f"no NP Atlas file at {p}", "records": []}
        try:
            con = sqlite3.connect(p.resolve().as_uri() + "?mode=ro", uri=True)
            try:
                tables = {r[0] for r in con.execute("SELECT name FROM sqlite_master WHERE type='table'")}
                table = "compound" if "compound" in tables else "compounds" if "compounds" in tables else None
                if table is None:
                    return {"status": "error", "reason": "NP Atlas file has no compound table", "records": []}
                rows = con.execute(f"SELECT npaid, name, smiles, inchikey FROM {table} WHERE name_lower = ?",
                                   (text.lower(),)).fetchall()
            finally:
                con.close()
        except sqlite3.Error as ex:
            return {"status": "error", "reason": f"NP Atlas unreadable: {ex}", "records": []}
        recs = [{"id": r[0], "title": r[1], "smiles": r[2], "inchikey": r[3]} for r in rows if r[2]]
        return {"status": "ok" if recs else "not_found", "records": recs}

    # -- a text (name or synonym) through every spelling ----------------------------------------------
    def _lookup(self, text: str, tried: list) -> dict:
        last = {"status": "not_found", "records": []}
        for q, how in variants(text):
            a = self.pubchem(q)
            src = "pubchem-cache" if a.get("from_cache") else "pubchem"
            tried.append({"query": q, "source": src, "outcome": a["status"] if a["status"] != "ok"
                          else f"{len(a['records'])} record(s)"})
            if a["status"] == "ok":
                return {"status": "ok", "records": a["records"], "query": q, "how": how, "source": src}
            if a["status"] in ("unavailable", "offline"):
                last = {"status": a["status"], "records": [], "reason": a.get("reason")}
                if a["status"] == "unavailable":
                    return last
            elif a["status"] == "error" and last["status"] == "not_found":
                last = {"status": "error", "records": [], "reason": a.get("reason")}
        return last

    def _npatlas_any(self, texts: list, tried: list):
        for t in texts:
            for q, how in variants(t):
                a = self.npatlas_lookup(q)
                if a is None:
                    return None
                tried.append({"query": q, "source": "npatlas", "outcome": a["status"] if a["status"] != "ok"
                              else f"{len(a['records'])} record(s)"})
                if a["status"] == "ok":
                    return {"status": "ok", "records": a["records"], "query": q, "how": how, "source": "npatlas"}
        return None

    # -- one name ---------------------------------------------------------------------------------------
    def resolve(self, name: str) -> dict:
        p = split_name(name)
        res = {"name": name, "status": None, "smiles": None, "inchikey": None, "source": None, "id": None,
               "title": None, "query": None, "how": list(p["notes"]), "tried": [], "warnings": [],
               "candidates": [], "reason": None}
        if p["refused"]:
            res.update(status="refused", reason=p["refused"])
            return res
        base = p["base"]
        tried = res["tried"]
        if re.fullmatch(r"[A-Z0-9\-]{2,6}", base) and not re.search(r"[a-z]", base):
            res["warnings"].append("the name is an abbreviation; check the structure is the one meant")
        word_syns = [t for t, k in p["synonyms"] if k == "name"]
        for t, k in p["synonyms"]:
            if k != "name":
                res["how"].append(f"parenthesis {t!r} not queried ({k})")
        if p["synonyms"]:
            res["how"].append("parenthesis removed")

        b = self._lookup(base, tried)
        if b["status"] == "unavailable":
            res.update(status="unavailable", reason=b.get("reason") or "PubChem unavailable")
            return res
        syn_answers = []
        for t in word_syns:
            a = self._lookup(t, tried)
            if a["status"] == "unavailable":
                res.update(status="unavailable", reason=a.get("reason") or "PubChem unavailable")
                return res
            if a["status"] == "ok":
                syn_answers.append((t, a))

        chosen, how_extra = None, []
        if b["status"] == "ok":
            groups = _group(b["records"])
            if len(groups) > 1:
                pick = None
                for t, a in syn_answers:              # the book's own synonym may single one out
                    sg = _group(a["records"])
                    if len(sg) == 1:
                        hit = [g for g in groups if g.get("inchikey") == sg[0].get("inchikey")]
                        if len(hit) == 1:
                            pick = hit[0]
                            how_extra.append(f"one of {len(groups)} records singled out by the synonym {t!r}")
                if pick is None:
                    return _ambiguous(res, groups, "this name")
                chosen = (pick, b)
            else:
                chosen = (groups[0], b)
            # synonyms must not contradict the name
            for t, a in syn_answers:
                sg = _group(a["records"])
                keys = {g.get("inchikey") for g in sg}
                ck = chosen[0].get("inchikey")
                if ck in keys:
                    how_extra.append(f"synonym {t!r} agrees")
                elif len(sg) == 1 and _skeleton(sg[0].get("inchikey")) == _skeleton(ck):
                    res["warnings"].append(f"synonym {t!r} gives the same skeleton with other stereo "
                                           f"({sg[0].get('inchikey')}); the name's record kept")
                elif len(sg) > 1:
                    res["warnings"].append(f"synonym {t!r} is ambiguous on PubChem; not used")
                else:
                    res.update(status="conflict", candidates=[_cand(chosen[0], base), _cand(sg[0], t)],
                               reason=f"the name and its synonym {t!r} are different structures")
                    return res
        elif syn_answers:
            t, a = syn_answers[0]
            sg = _group(a["records"])
            if len(sg) > 1:
                return _ambiguous(res, sg, f"the synonym {t!r} (the name itself is unknown)")
            chosen = (sg[0], a)
            res["warnings"].append(f"resolved by the parenthetical synonym {t!r} only")
        else:
            n = self._npatlas_any([base] + word_syns, tried)
            if n is not None and n["status"] == "ok":
                ng = _group(n["records"])
                if len(ng) > 1:
                    return _ambiguous(res, ng, "this name in NP Atlas")
                chosen = (ng[0], n)
            elif b["status"] == "offline":
                res.update(status="not_found", reason="offline (the default): not in the cache" +
                           (" nor in NP Atlas" if self.npatlas else "") +
                           "; --online asks PubChem -- for a PUBLISHED compound's name only")
                return res
            elif b["status"] == "error":
                res.update(status="error", reason=b.get("reason"))
                return res
            else:
                res.update(status="not_found", reason="PubChem knows no compound by this name under any "
                           "spelling tried" + (", nor does NP Atlas" if self.npatlas else ""))
                return res

        rec, ans = chosen
        # NP Atlas cross-check of a PubChem answer
        if ans["source"] != "npatlas" and self.npatlas:
            n = self._npatlas_any([base], tried)
            if n is not None and n["status"] == "ok":
                ng = _group(n["records"])
                keys = {g.get("inchikey") for g in ng}
                if rec.get("inchikey") in keys:
                    how_extra.append("NP Atlas agrees")
                elif any(_skeleton(g.get("inchikey")) == _skeleton(rec.get("inchikey")) for g in ng):
                    res["warnings"].append("NP Atlas has the same skeleton with other stereo: " +
                                           ", ".join(f"{g['id']} {g.get('inchikey')}" for g in ng))
                else:
                    res.update(status="conflict", candidates=[_cand(rec, "pubchem")] + [_cand(g, "npatlas") for g in ng],
                               reason="PubChem and NP Atlas give different structures for this name")
                    return res
        facts = _rdkit_facts(rec["smiles"])
        if facts["parsed"] is False:
            res.update(status="error", candidates=[_cand(rec)],
                       reason="the source SMILES does not parse in RDKit; not returned")
            return res
        res.update(status="resolved", smiles=rec["smiles"], inchikey=rec.get("inchikey"), source=ans["source"],
                   id=rec.get("id"), title=rec.get("title"), query=ans["query"])
        res["how"] += ans["how"] + how_extra
        if rec.get("other_ids"):
            res["how"].append(f"{len(rec['other_ids']) + 1} records with one InChIKey (ids {rec['other_ids']} too)")
        res["inchikey_rdkit"] = facts["inchikey"]
        res["undefined_stereo"] = facts["undefined_stereo"]
        if facts["inchikey"] and rec.get("inchikey") and facts["inchikey"] != rec["inchikey"]:
            res["warnings"].append(f"source InChIKey {rec['inchikey']} differs from RDKit's {facts['inchikey']}")
        if not rec.get("inchikey"):
            res["inchikey"] = facts["inchikey"]
            res["warnings"].append("the source gave no InChIKey; RDKit's is reported")
        if facts["undefined_stereo"]:
            res["warnings"].append(f"{facts['undefined_stereo']} stereo element(s) left undefined by the source")
        if "." in rec["smiles"]:
            res["warnings"].append("multi-component record (salt, mixture or complex)")
        res["warnings"] += title_warnings([base] + word_syns, rec.get("title"))
        if ans["source"] == "npatlas":
            res["warnings"].append("single source (NP Atlas only, no second record): unconfirmed")
        if facts.get("charge") and "." not in rec["smiles"] and not _ION_WORDS.search(base):
            res["warnings"].append(f"the record is a charged species (net charge {facts['charge']:+d}) and the name "
                                   "names no ion: check that the neutral compound is not meant")
        return res

    def resolve_many(self, names, done=None, progress=None, on_result=None):
        """Resolve names in order; stop after BATCH_STOP_AFTER names in a row stayed unavailable."""
        done = dict(done or {})
        streak, aborted = 0, False
        for i, n in enumerate(names):
            if n in done and done[n].get("status") not in ("unavailable", "error", None):
                continue
            r = self.resolve(n)
            done[n] = r
            if on_result:
                on_result(n, r, done)
            streak = streak + 1 if r["status"] == "unavailable" else 0
            if progress:
                progress(i + 1, len(names), n, r)
            if streak >= BATCH_STOP_AFTER:
                aborted = True
                break
        return done, aborted


def _ambiguous(res: dict, groups: list, what: str) -> dict:
    """Several structures under one name: list them all, choose none, and say whether only stereo differs."""
    cands = []
    for g in groups:
        c = _cand(g)
        c["undefined_stereo"] = _rdkit_facts(g.get("smiles"))["undefined_stereo"]
        cands.append(c)
    skel = {_skeleton(g.get("inchikey")) for g in groups}
    if len(skel) == 1 and None not in skel:
        kind = "stereo"
        flat = sum(1 for c in cands if c["undefined_stereo"])
        why = (f"{len(groups)} records of ONE skeleton differ in stereo ({len(groups) - flat} fully defined, "
               f"{flat} with stereo left undefined)")
    else:
        kind = "skeleton"
        why = f"{len(groups)} different skeletons"
    res.update(status="ambiguous", ambiguity=kind, candidates=cands,
               reason=f"{why} under {what}; none chosen -- pick by id")
    return res


def _cand(rec: dict, via: str | None = None) -> dict:
    c = {"id": rec.get("id"), "title": rec.get("title"), "smiles": rec.get("smiles"), "inchikey": rec.get("inchikey")}
    if via:
        c["via"] = via
    return c


# ---------------------------------------------------------------------------------------------------------
# selftest (offline: canned PubChem answers, a fake clock)
# ---------------------------------------------------------------------------------------------------------
def _pc(*recs):
    return json.dumps({"PropertyTable": {"Properties": [
        {"CID": c, "SMILES": s, "InChIKey": k, "MolecularFormula": "", "Title": t} for c, s, k, t in recs]}}).encode()


class _FakeNet:
    """PubChem stand-in: answers from a table, a clock that only moves when we sleep or a request is made."""

    def __init__(self, table, latency=0.3):
        self.table = {k: list(v) if isinstance(v, list) else [v] for k, v in table.items()}
        self.t = 0.0
        self.calls, self.sleeps = [], []
        self.latency = latency

    def clock(self):
        return self.t

    def sleep(self, s):
        self.sleeps.append(s)
        self.t += s

    def transport(self, q):
        self.calls.append((q, self.t))
        self.t += self.latency
        seq = self.table.get(q)
        if not seq:
            return 404, {}, b'{"Fault": {"Code": "PUGREST.NotFound"}}'
        ans = seq.pop(0) if len(seq) > 1 else seq[0]
        st, body = ans if isinstance(ans, tuple) else (200, ans)
        return st, ({"Retry-After": "0"} if st == 503 else {}), body


def selftest() -> int:
    tmp = Path(tempfile.mkdtemp(prefix="name2smiles-selftest-"))
    try:
        return _selftest_in(tmp)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)          # canned caches and a toy NP Atlas file only


def _selftest_in(tmp: Path) -> int:
    fails, n, skipped = [], 0, []
    # Without RDKit (a bare python3, as the repo's pre-commit runs every advertised --selftest) the
    # RDKit-backed checks are SKIPPED and said so; they are never counted as passed.
    have_rdkit = _rdkit_facts("C")["parsed"] is not None

    def skip(label):
        skipped.append(label)
        print(f"  [SKIP] no RDKit: {label} not exercised")

    def check(label, cond, extra=""):
        nonlocal n
        n += 1
        print(f"  {'PASS' if cond else 'FAIL'}  {n:2d} {label}" + (f" :: {extra}" if extra and not cond else ""))
        if not cond:
            fails.append(label)

    PIN = ("CC1(C2CCC(=C)C1C2)C", "WTARULDDTDQWMU-UHFFFAOYSA-N")
    RAPA = ("C[C@H]1CC[C@@H]2C[C@@H](OC)C(O2)C1", "AAAAAAAAAAAAAA-AAAAAAAAAA-N")   # canned, not a real record
    ETOH = ("CCO", "LFQSCWFLJHTTHZ-UHFFFAOYSA-N")
    MEOH = ("CO", "OKKJLVBELUTLKV-UHFFFAOYSA-N")
    LALA = ("C[C@H](N)C(=O)O", "QNAYBMKLOCPYGJ-REOHCLBHSA-N")
    DALA = ("C[C@@H](N)C(=O)O", "QNAYBMKLOCPYGJ-UWTATZPHSA-N")

    def mk(table, **kw):
        net = _FakeNet(table)
        kw.setdefault("offline", False)          # the canned transport stands in for PubChem: nothing is sent
        r = Resolver(cache_path=kw.pop("cache", tmp / f"c{n}.json"), transport=net.transport, sleep=net.sleep,
                     clock=net.clock, **kw)
        return net, r

    # 1 Greek letters written out (PubChem 404s the Greek form)
    net, r = mk({"beta-Pinene": _pc((14896, *PIN, "Beta-Pinene"))})
    x = r.resolve("β-Pinene")
    check("Greek: 'β-Pinene' is sent as 'beta-Pinene' and resolves with SMILES + InChIKey + source",
          net.calls and net.calls[0][0] == "beta-Pinene" and x["status"] == "resolved" and x["smiles"] == PIN[0]
          and x["inchikey"] == PIN[1] and x["source"] == "pubchem" and x["id"] == 14896, (net.calls, x))
    # 2 undefined stereo is reported, not hidden (counted by RDKit)
    if have_rdkit:
        check("undefined stereo counted and warned (beta-pinene: 2 bridgeheads)",
              x.get("undefined_stereo") == 2 and any("undefined" in w for w in x["warnings"]), x)
    else:
        skip("undefined-stereo count")
    # 3 typography
    got = [normalize_typography(s)[0] for s in ("ent -Kaurene", "4′ -O-Methylnorbelladine", "Teicoplanin T-A2–1",
                                                "Nicotinic acid (vitamin B3 )", "Di\u00adhydro\ufb02avone")]
    check("typography: stray space before hyphen, prime, en dash, inner spaces, soft hyphen + ligature",
          got == ["ent-Kaurene", "4'-O-Methylnorbelladine", "Teicoplanin T-A2-1", "Nicotinic acid (vitamin B3)",
                  "Dihydroflavone"], got)
    # 4 stereo descriptors and compound numbers
    a, b_, c = split_name("(+)-Catechin"), split_name("(2S,3R)-Butanediol"), split_name("Rhynchophylline (6)")
    check("'(+)-Catechin' / '(2S,3R)-...' kept whole; trailing '(6)' is a compound number, not a synonym",
          a["base"] == "(+)-Catechin" and not a["synonyms"] and b_["base"] == "(2S,3R)-Butanediol"
          and c["base"] == "Rhynchophylline" and not c["synonyms"], (a, b_, c))
    # 5 synonym agreement; the full string with its parenthesis is never sent
    net, r = mk({"Rapamycin": _pc((5284616, *RAPA, "Sirolimus")), "sirolimus": _pc((5284616, *RAPA, "Sirolimus"))})
    x = r.resolve("Rapamycin (sirolimus)")
    qs = [q for q, _ in net.calls]
    check("'Name (synonym)': name and synonym queried, agree -> resolved; full string never sent",
          x["status"] == "resolved" and qs == ["Rapamycin", "sirolimus"] and any("agrees" in h for h in x["how"]), (qs, x))
    # 6 conflict
    net, r = mk({"Diplopterol": _pc((1, *ETOH, "Diplopterol")), "hopanol": _pc((2, *MEOH, "Hopan-3-ol"))})
    x = r.resolve("Diplopterol (hopanol)")
    check("name and synonym name different skeletons -> CONFLICT, no SMILES, both listed",
          x["status"] == "conflict" and x["smiles"] is None and len(x["candidates"]) == 2, x)
    # 7 abbreviations: never queried in parentheses; alone in parentheses = refused, no request
    net, r = mk({"Farnesyl diphosphate": _pc((445713, *ETOH, "FPP")), "FPP": _pc((9, *MEOH, "Barnidipine"))})
    x = r.resolve("Farnesyl diphosphate (FPP)")
    y = r.resolve("(DMAPP)")
    check("'(FPP)' never sent (only the name is); '(DMAPP)' alone refused without a request",
          [q for q, _ in net.calls] == ["Farnesyl diphosphate"] and x["status"] == "resolved" and x["smiles"] == ETOH[0]
          and y["status"] == "refused", (net.calls, x["status"], y))
    # 8 ambiguous
    net, r = mk({"Alanine": _pc((5950, *LALA, "L-Alanine"), (71080, *DALA, "D-Alanine"))})
    x = r.resolve("Alanine")
    check("two records with different InChIKeys -> AMBIGUOUS, none chosen, both listed, 'stereo' (one skeleton)",
          x["status"] == "ambiguous" and x["smiles"] is None and len(x["candidates"]) == 2
          and x.get("ambiguity") == "stereo", x)
    net, r = mk({"Spirit": _pc((702, *ETOH, "Ethanol"), (887, *MEOH, "Methanol"))})
    x = r.resolve("Spirit")
    check("two records of different skeletons -> AMBIGUOUS 'skeleton'", x["status"] == "ambiguous"
          and x.get("ambiguity") == "skeleton" and x["smiles"] is None, x)
    # 9 duplicates with one InChIKey are one answer
    net, r = mk({"Ethanol": _pc((702, *ETOH, "Ethanol"), (9999, *ETOH, "Ethanol dup"))})
    x = r.resolve("Ethanol")
    check("two records with ONE InChIKey -> resolved, lowest id", x["status"] == "resolved" and x["id"] == 702, x)
    # 10 refusals before any request
    net, r = mk({})
    refs = {s: r.resolve(s)["status"] for s in ("Cardenolides", "Ginkgolic acids", "Transketolase", "7-phosphate)",
                                                 "487*", "D- and L-", "Marker degradation", "Psoralen–DNA adduct")}
    check("class names, enzymes, fragments and process words refused with zero requests",
          all(v == "refused" for v in refs.values()) and not net.calls, (refs, net.calls))
    # 11 polite rate: >= 1.2 s between consecutive requests, also when a smaller interval is asked for
    net, r = mk({"A1": _pc((1, *ETOH, "a")), "A2": _pc((2, *MEOH, "b")), "A3": _pc((3, *LALA, "c"))},
                min_interval=0.2)
    for q in ("A1", "A2", "A3"):
        r.resolve(q)
    gaps = [b2[1] - b1[1] for b1, b2 in zip(net.calls, net.calls[1:])]
    check("requests >= 1.2 s apart (interval 0.2 asked, raised to 1.2)",
          len(gaps) == 2 and min(gaps) >= MIN_INTERVAL_S - 1e-9 and r.interval == MIN_INTERVAL_S, gaps)
    # 12 exponential back-off on 503
    net, r = mk({"Busy": [(503, b""), (503, b""), (503, b""), (200, _pc((5, *ETOH, "Busy")))]})
    x = r.resolve("Busy")
    s = net.sleeps
    check("503 x3 then 200 -> resolved after back-off sleeps that double (2, 4, 8 s)",
          x["status"] == "resolved" and len(net.calls) == 4 and s[:3] == [2.0, 4.0, 8.0], (s, x["status"]))
    # 13 persistent 503: unavailable, not cached; a batch stops after three such names
    cache13 = tmp / "c13.json"
    net, r = mk({q: (503, b"") for q in ("B1", "B2", "B3", "B4")}, cache=cache13)
    done, aborted = r.resolve_many(["B1", "B2", "B3", "B4"])
    cached = json.loads(cache13.read_text())["entries"] if cache13.exists() else {}
    check("persistent 503 -> 'unavailable', never cached, batch stops after 3 names (B4 untouched)",
          aborted and set(done) == {"B1", "B2", "B3"} and all(v["status"] == "unavailable" for v in done.values())
          and not any(k.startswith("b") for k in cached), (aborted, list(done), cached))
    # 14 cache: answers (incl. not found) are reused, no new request; default location outside the repo
    cache14 = tmp / "c14.json"
    net, r = mk({"Ethanol": _pc((702, *ETOH, "Ethanol"))}, cache=cache14)
    r.resolve("Ethanol"); r.resolve("Nonexistentium")
    n1 = len(net.calls)
    net2 = _FakeNet({})
    r2 = Resolver(cache_path=cache14, transport=net2.transport, sleep=net2.sleep, clock=net2.clock)
    x, y = r2.resolve("ethanol"), r2.resolve("Nonexistentium")
    skill_dir = Path(__file__).resolve().parents[1]
    check("cache reused (found and not found) with zero requests; default cache under ~/.cache, outside the skill",
          n1 == 2 and not net2.calls and x["status"] == "resolved" and x["source"] == "pubchem-cache"
          and y["status"] == "not_found" and str(DEFAULT_CACHE).startswith(str(Path.home() / ".cache"))
          and skill_dir not in DEFAULT_CACHE.parents, (n1, net2.calls, x["status"], y["status"]))
    # 15 the request itself: POST to PubChem only, a generic User-Agent without personal data
    req = build_request("beta-Pinene")
    ua = req.get_header("User-agent") or ""
    user = os.environ.get("USER") or os.environ.get("LOGNAME") or "\0"
    check("request: POST to pubchem.ncbi.nlm.nih.gov, name in the body, generic User-Agent (no e-mail, no user)",
          req.get_method() == "POST" and urllib.parse.urlparse(req.full_url).hostname == "pubchem.ncbi.nlm.nih.gov"
          and b"beta-Pinene" in req.data and ua == USER_AGENT and "@" not in ua and user not in ua
          and str(Path.home()) not in ua, (req.full_url, ua))
    # 16 offline: no request at all, cache still answers
    net, r = mk({"Ethanol": _pc((702, *ETOH, "Ethanol"))}, cache=cache14, offline=True)
    x, y = r.resolve("Ethanol"), r.resolve("Methanol")
    check("--offline: zero requests; cached name resolved, uncached name not_found",
          not net.calls and x["status"] == "resolved" and y["status"] == "not_found", (net.calls, x["status"], y))
    # 17 NP Atlas: fallback when PubChem has nothing; ambiguity there refused; file opened read-only
    db = tmp / "npa.sqlite"
    con = sqlite3.connect(db)
    con.execute("CREATE TABLE compound (npaid TEXT, name TEXT, name_lower TEXT, smiles TEXT, inchikey TEXT)")
    con.executemany("INSERT INTO compound VALUES (?,?,?,?,?)", [
        ("NPA1", "Ivermectin", "ivermectin", *ETOH), ("NPA2", "Twinone", "twinone", *ETOH),
        ("NPA3", "Twinone", "twinone", *MEOH), ("NPA4", "Rapamycin", "rapamycin", *MEOH)])
    con.commit(); con.close()
    before = (db.stat().st_mtime_ns, db.read_bytes())
    net, r = mk({"Rapamycin": _pc((5284616, *ETOH, "Sirolimus"))}, npatlas=str(db))
    x, y, z = r.resolve("Ivermectin"), r.resolve("Twinone"), r.resolve("Rapamycin")
    check("NP Atlas: used when PubChem 404s; two structures there -> ambiguous; skeleton clash with PubChem -> "
          "conflict; file unchanged",
          x["status"] == "resolved" and x["source"] == "npatlas" and x["id"] == "NPA1" and y["status"] == "ambiguous"
          and z["status"] == "conflict" and (db.stat().st_mtime_ns, db.read_bytes()) == before, (x, y, z))
    # 18 source InChIKey checked against RDKit's
    if not have_rdkit:
        skip("source-InChIKey cross-check")
        skip("unparseable source SMILES")
    else:
        net, r = mk({"Wrongkey": _pc((7, "CCO", "OKKJLVBELUTLKV-UHFFFAOYSA-N", "x"))})
        x = r.resolve("Wrongkey")
        check("source InChIKey that does not match its own SMILES is warned (RDKit's is reported)",
              x["status"] == "resolved" and x["inchikey_rdkit"] == ETOH[1] and any("differs" in w for w in x["warnings"]), x)
        # 19 unparseable source SMILES -> not returned
        net, r = mk({"Broken": _pc((8, "C1CC(", "XXXXXXXXXXXXXX-XXXXXXXXXX-N", "x"))})
        x = r.resolve("Broken")
        check("source SMILES RDKit cannot parse -> error, no SMILES returned", x["status"] == "error" and x["smiles"] is None, x)
    # 20 word synonym rescues an unknown name; abbreviation as the entry's own name is warned
    net, r = mk({"ecstasy": _pc((1615, *ETOH, "MDMA")), "LSD": _pc((5761, *MEOH, "Lysergide"))})
    x, y = r.resolve("Methylenedioxy-whatever (ecstasy)"), r.resolve("LSD")
    check("unknown name + word synonym -> resolved with a warning; 'LSD' resolved with an abbreviation warning",
          x["status"] == "resolved" and any("synonym" in w for w in x["warnings"]) and y["status"] == "resolved"
          and any("abbreviation" in w for w in y["warnings"]), (x, y))
    # 22 (v46) NO NETWORK BY DEFAULT: a Resolver made without offline=, and main() without --online, send
    # nothing (the transport is never called) -- the cache still answers
    net = _FakeNet({"Ethanol": _pc((702, *ETOH, "Ethanol"))})
    r0 = Resolver(cache_path=tmp / "c22.json", transport=net.transport, sleep=net.sleep, clock=net.clock)
    x0 = r0.resolve("Ethanol")
    real_transport = http_transport
    sent = []
    globals()["http_transport"] = lambda q, timeout=30.0: sent.append(q) or (404, {}, b"")
    try:
        import contextlib as _cl, io as _io
        with _cl.redirect_stdout(_io.StringIO()), _cl.redirect_stderr(_io.StringIO()):
            rc0 = main(["--cache", str(tmp / "c22b.json"), "Methanol"])
            rc1 = main(["--cache", str(tmp / "c22b.json"), "--online", "Methanol"])
    finally:
        globals()["http_transport"] = real_transport
    check("default is offline: no request from Resolver() or from main() without --online; --online asks [control]",
          not net.calls and x0["status"] == "not_found" and "offline (the default)" in (x0["reason"] or "")
          and rc0 == 1 and sent == ["Methanol"] and rc1 == 1, (net.calls, x0, sent))
    # 23 (v46) the record's title is held against the name: another title is said, a Greek locant missing from
    # it is a CHECK; the record's own name gives no warning [control]
    net, r = mk({"beta-Phenylalanine": _pc((6140, *LALA, "L-Phenylalanine")), "Alanine": _pc((5950, *LALA, "Alanine"))})
    x, y = r.resolve("β-Phenylalanine"), r.resolve("Alanine")
    check("title check: 'beta-Phenylalanine' answered by 'L-Phenylalanine' is warned with a CHECK on 'beta'; "
          "'Alanine' titled Alanine is not",
          any("title is 'L-Phenylalanine'" in w for w in x["warnings"]) and any(w.startswith("CHECK") and "'beta'" in w
                                                                               for w in x["warnings"])
          and not any("title" in w for w in y["warnings"]), (x["warnings"], y["warnings"]))
    # 24 (v46) full-width brackets and letters are ASCII; 'Name(ABBR)' with no space is split, the abbreviation
    # never sent; a stereo or ring parenthesis without a space stays part of the name [control]
    p1, p2, p3 = split_name("Farnesyl diphosphate\uff08FPP\uff09"), split_name("Farnesyl diphosphate(FPP)"), \
        split_name("\uff2c\uff0d\uff24\uff4f\uff50\uff41")
    p4 = split_name("Quinolin-2(1H)-one")
    check("full-width: full-width brackets around FPP, and '(FPP)' without a space, split off as an abbreviation; "
          "full-width L-Dopa read as L-Dopa; '2(1H)' kept",
          p1["base"] == "Farnesyl diphosphate" and p1["synonyms"] == [("FPP", "abbreviation")]
          and p2["base"] == "Farnesyl diphosphate" and p3["base"] == "L-Dopa" and p4["base"] == "Quinolin-2(1H)-one",
          (p1, p2, p3, p4))
    # 21 the book's synonym singles out one of several records
    net, r = mk({"Alanine": _pc((5950, *LALA, "L-Alanine"), (71080, *DALA, "D-Alanine")),
                 "L-alanine": _pc((5950, *LALA, "L-Alanine"))})
    x = r.resolve("Alanine (L-alanine)")
    check("ambiguous name, synonym matches exactly one record -> that record, said so",
          x["status"] == "resolved" and x["id"] == 5950 and any("singled out" in h for h in x["how"]), x)

    print(f"== name2smiles selftest: {n - len(fails)}/{n} passed" +
          (f"; {len(skipped)} skipped (no RDKit: run with the venv python to exercise them)" if skipped else "") +
          " ==")
    return 0 if not fails else 1


# ---------------------------------------------------------------------------------------------------------
def _read_names(path: str) -> list[str]:
    txt = Path(path).read_text(encoding="utf-8")
    try:
        d = json.loads(txt)
        if isinstance(d, list):
            return [str(x) for x in d]
        if isinstance(d, dict):
            return [str(k) for k in d]
    except ValueError:
        pass
    return [ln.strip() for ln in txt.splitlines() if ln.strip() and not ln.startswith("#")]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("names", nargs="*")
    ap.add_argument("--batch", help="file: one name per line, or a JSON list / dict of names")
    ap.add_argument("--out", help="JSON result file for --batch (resumed if it exists)")
    ap.add_argument("--cache", help=f"cache file (default {DEFAULT_CACHE}; $CHEM_NAME2SMILES_CACHE)")
    ap.add_argument("--npatlas", help="local NP Atlas SQLite (read-only; $CHEM_NPATLAS_DB)")
    ap.add_argument("--online", action="store_true",
                    help="ask PubChem (pubchem.ncbi.nlm.nih.gov): the NAME leaves this machine -- never for an "
                         "unpublished compound. Default: no network, cache and NP Atlas only")
    ap.add_argument("--offline", action="store_true", help="no network: cache and NP Atlas only (the default)")
    ap.add_argument("--refresh", action="store_true", help="ask PubChem again even when the cache has an answer")
    ap.add_argument("--interval", type=float, default=MIN_INTERVAL_S, help="seconds between requests (>= 1.2)")
    ap.add_argument("--selftest", action="store_true")
    a = ap.parse_args(argv)
    if a.selftest:
        return selftest()
    if not a.names and not a.batch:
        ap.print_usage()
        return 2
    if a.online and a.offline:
        ap.error("--online and --offline exclude each other")
    r = Resolver(cache_path=a.cache, npatlas=a.npatlas, offline=not a.online, refresh=a.refresh,
                 min_interval=a.interval, log=lambda m: print(m, file=sys.stderr, flush=True))
    if a.batch:
        names = _read_names(a.batch)
        done = {}
        if a.out and os.path.exists(a.out):
            done = json.loads(Path(a.out).read_text(encoding="utf-8"))

        def save(_n, _r, d):
            if a.out:
                tmp = a.out + ".tmp"
                Path(tmp).write_text(json.dumps(d, ensure_ascii=False, indent=1), encoding="utf-8")
                os.replace(tmp, a.out)

        def prog(i, tot, nm, res):
            print(f"{i}/{tot} {res['status']:<11} {nm}", file=sys.stderr, flush=True)

        done, aborted = r.resolve_many(names, done=done, progress=prog, on_result=save)
        counts = {}
        for nm in names:
            st = done.get(nm, {}).get("status", "not reached")
            counts[st] = counts.get(st, 0) + 1
        print(json.dumps({"names": len(names), "requests": r.requests, "counts": counts, "aborted": aborted}))
        if not a.out:
            print(json.dumps(done, ensure_ascii=False, indent=1))
        if aborted:
            print("stopped: PubChem stayed unavailable for 3 names in a row; rerun later (answers are cached)",
                  file=sys.stderr)
            return 3
        return 0 if all(done.get(nm, {}).get("status") == "resolved" for nm in names) else 1
    results = [r.resolve(nm) for nm in a.names]
    print(json.dumps(results if len(results) > 1 else results[0], ensure_ascii=False, indent=1))
    return 0 if all(x["status"] == "resolved" for x in results) else 1


if __name__ == "__main__":
    sys.exit(main())

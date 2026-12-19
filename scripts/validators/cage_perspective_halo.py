#!/usr/bin/env python3
"""cage_perspective_halo.py (P2-2) - CDXML crossing-halo post-processor & checker.
MIT License. Clean-room, stdlib only."""
import sys, os, math, xml.etree.ElementTree as ET

MOD = "CAGE_PERSPECTIVE_HALO"
FRONT_D = {"Bold", "WedgeBegin", "WedgeEnd", "Wedge"}
BACK_D = {"Dash", "WedgedHashBegin", "WedgedHashEnd", "Hash", "Dashed"}
MODES = {"cdxml_crossing_only", "cdxml_crossing_plus_halo", "cdxml_crossing_plus_gap"}

def _load(x):
    if isinstance(x, ET.Element):
        return x
    if isinstance(x, os.PathLike):
        return ET.parse(os.fspath(x)).getroot()
    if isinstance(x, str) and not x.lstrip().startswith("<") and os.path.exists(x):
        return ET.parse(x).getroot()
    return ET.fromstring(x)

def _pt(s):
    v = [float(t) for t in (s or "0 0").split()]
    return (v[0], v[1]) if len(v) > 1 else (0.0, 0.0)

def _top_frags(root):
    out = []
    def walk(e, in_frag):
        for c in e:
            if c.tag == "fragment":
                if not in_frag and c.get("NodeType") != "Nickname":
                    out.append(c)
                continue  # never descend: nested Nickname/inner fragments skipped
            if c.tag == "n" and c.get("NodeType") in ("Nickname", "Fragment"):
                continue
            walk(c, in_frag)
    if root.tag == "fragment":
        out.append(root)
    else:
        walk(root, False)
    return out

def _frag_geom(fr):
    nodes = {c.get("id"): _pt(c.get("p")) for c in fr if c.tag == "n"}
    bonds = [c for c in fr if c.tag == "b" and c.get("B") in nodes and c.get("E") in nodes]
    return nodes, bonds

def _cross(p1, p2, p3, p4, eps=1e-6):
    def o(a, b, c): return (b[0]-a[0])*(c[1]-a[1]) - (b[1]-a[1])*(c[0]-a[0])
    d1, d2, d3, d4 = o(p3, p4, p1), o(p3, p4, p2), o(p1, p2, p3), o(p1, p2, p4)
    if ((d1 > eps and d2 < -eps) or (d1 < -eps and d2 > eps)) and \
       ((d3 > eps and d4 < -eps) or (d3 < -eps and d4 > eps)):
        t = d1 / (d1 - d2)
        return (p1[0] + t*(p2[0]-p1[0]), p1[1] + t*(p2[1]-p1[1]))
    return None

def find_crossings(root):
    res = []
    for fr in _top_frags(root):
        nodes, bonds = _frag_geom(fr)
        for i in range(len(bonds)):
            a = bonds[i]
            for b in bonds[i+1:]:
                if {a.get("B"), a.get("E")} & {b.get("B"), b.get("E")}:
                    continue  # shared atom (bridgehead) - not a crossing
                x = _cross(nodes[a.get("B")], nodes[a.get("E")], nodes[b.get("B")], nodes[b.get("E")])
                if x:
                    res.append((fr, a, b, x, nodes))
    return res

def _score(bond, z_map):
    if z_map:
        zs = [z_map.get(bond.get(k)) for k in ("B", "E")]
        zs = [z for z in zs if z is not None]
        if zs:
            return sum(zs) / len(zs)
    d = bond.get("Display", "")
    return 1.0 if d in FRONT_D else (-1.0 if d in BACK_D else 0.0)

def resolve(a, b, z_map=None):
    sa, sb = _score(a, z_map), _score(b, z_map)
    if sa == sb:
        return (a, b, False)
    return (a, b, True) if sa > sb else (b, a, True)

def _tag(bond, name, val):
    for t in bond.findall("objecttag"):
        if t.get("Name") == name:
            t.set("Value", val); return
    ET.SubElement(bond, "objecttag", {"Name": name, "Value": val})

def _has_tag(e, name, val=None):
    return any(t.get("Name") == name and (val is None or t.get("Value") == val)
               for t in e.findall("objecttag"))

def _next_id(root):
    m = 0
    for e in root.iter():
        try: m = max(m, int(e.get("id", "0")))
        except ValueError: pass
    return m + 1

def apply_crossing_halos(xml_or_path, z_map=None, mode="cdxml_crossing_plus_halo"):
    if mode not in MODES:
        raise ValueError("bad mode " + mode)
    root = _load(xml_or_path)
    nid = _next_id(root)
    rep = {"crossings": 0, "resolved": 0, "ambiguous": 0, "halos": 0, "gaps": 0, "pairs": []}
    for fr, a, b, x, nodes in find_crossings(root):
        rep["crossings"] += 1
        front, back, ok = resolve(a, b, z_map)
        rep["resolved" if ok else "ambiguous"] += 1
        prev = [s for s in (back.get("CrossingBonds") or "").split() if s]
        if front.get("id") not in prev:
            prev.append(front.get("id"))
        back.set("CrossingBonds", " ".join(prev))
        _tag(front, "designed_crossing", "1"); _tag(back, "designed_crossing", "1")
        _tag(front, "crossing_role", "front"); _tag(back, "crossing_role", "back")
        rep["pairs"].append({"front": front.get("id"), "back": back.get("id"),
                             "at": [round(x[0], 3), round(x[1], 3)], "certain": ok})
        if mode == "cdxml_crossing_plus_halo":
            p, q = nodes[front.get("B")], nodes[front.get("E")]
            L = math.hypot(q[0]-p[0], q[1]-p[1]) or 1.0
            ux, uy = (q[0]-p[0])/L, (q[1]-p[1])/L
            h = min(4.0, L/4)
            s = (x[0]-ux*h, x[1]-uy*h); e = (x[0]+ux*h, x[1]+uy*h)
            g = ET.Element("graphic", {"id": str(nid), "GraphicType": "Line",
                "LineType": "Solid", "color": "white", "BgColor": "white", "LineWidth": "4",
                "BoundingBox": "%.2f %.2f %.2f %.2f" % (e[0], e[1], s[0], s[1]), "Z": "%d" % nid})
            ET.SubElement(g, "objecttag", {"Name": "role", "Value": "crossing_halo"})
            ET.SubElement(g, "objecttag", {"Name": "halo_for", "Value": front.get("id")})
            nid += 1
            kids = list(fr); idx = kids.index(front)  # insert just before front -> drawn behind it
            fr.insert(idx, g); rep["halos"] += 1
            front.set("Z", str(nid)); nid += 1
        elif mode == "cdxml_crossing_plus_gap":
            _tag(back, "gap_cut", "%.2f %.2f" % x); rep["gaps"] += 1
    return ET.tostring(root, encoding="unicode"), rep

def _ring_centroids(root):
    cents = []
    for fr in _top_frags(root):
        nodes, bonds = _frag_geom(fr)
        adj = {}
        for b in bonds:
            adj.setdefault(b.get("B"), set()).add(b.get("E"))
            adj.setdefault(b.get("E"), set()).add(b.get("B"))
        seen = set()
        for s in adj:  # small cycles (3..7) via DFS
            stack = [(s, [s])]
            while stack:
                v, path = stack.pop()
                for w in adj[v]:
                    if w == s and len(path) >= 3:
                        key = frozenset(path)
                        if key not in seen:
                            seen.add(key)
                            pts = [nodes[k] for k in path]
                            cents.append((sum(p[0] for p in pts)/len(pts),
                                          sum(p[1] for p in pts)/len(pts),
                                          max(math.hypot(p[0]-pts[0][0], p[1]-pts[0][1]) for p in pts)))
                    elif w not in path and len(path) < 7 and w > s:
                        stack.append((w, path+[w]))
        for v, nb in adj.items():  # allyl centres
            if len(nb) >= 2:
                pts = [nodes[k] for k in list(nb)[:2]] + [nodes[v]]
                cents.append((sum(p[0] for p in pts)/3, sum(p[1] for p in pts)/3, 25.0))
    return cents

def _curve_mid(c):
    v = [float(t) for t in (c.get("CurvePoints") or "").split()]
    if len(v) < 2: return None
    pts = list(zip(v[0::2], v[1::2]))
    return pts[len(pts)//2], pts

def check_cage_and_curves(xml_or_path):
    root = _load(xml_or_path)
    f = []
    def add(rule, sev, obj, msg): f.append({"rule": rule, "severity": sev, "id": obj, "msg": msg})
    halo_for = set()
    for g in root.iter("graphic"):
        for t in g.findall("objecttag"):
            if t.get("Name") == "halo_for": halo_for.add(t.get("Value"))
    nx = 0
    for fr, a, b, x, nodes in find_crossings(root):
        nx += 1
        marked = any(bd.get("CrossingBonds") for bd in (a, b)) or \
                 a.get("id") in halo_for or b.get("id") in halo_for
        if not marked:
            add("CAGE-CROSSING-UNMARKED", "FAIL", a.get("id") + "x" + b.get("id"),
                "bond crossing without CrossingBonds or halo")
        elif not (_has_tag(a, "designed_crossing", "1") and _has_tag(b, "designed_crossing", "1")):
            add("CAGE-CROSSING-UNMARKED", "WARN", a.get("id") + "x" + b.get("id"),
                "missing designed_crossing objecttag")
    # bridgeheads: bonds sharing an atom are exempt (counted for info)
    bh = 0
    for fr in _top_frags(root):
        deg = {}
        for b in _frag_geom(fr)[1]:
            for k in ("B", "E"): deg[b.get(k)] = deg.get(b.get(k), 0) + 1
        bh += sum(1 for d in deg.values() if d >= 3)
    if bh:
        add("CAGE-BRIDGEHEAD-EXEMPT", "INFO", "-", "%d bridgehead(s) exempt from crossing test" % bh)
    cents = None
    for c in root.iter("curve"):
        role = next((t.get("Value") for t in c.findall("objecttag") if t.get("Name") == "role"), None)
        heads = [k for k in ("ArrowheadHead", "ArrowheadTail") if c.get(k) and c.get(k) != "None"]
        is_deloc = role == "deloc_arc" or (not heads and c.get("ArrowheadType") is None)
        if not is_deloc: continue
        cid = c.get("id", "?")
        if heads:
            add("GR6-CURVE-DELOC-ARROWHEAD", "FAIL", cid, "deloc arc carries " + ",".join(heads))
        if role != "deloc_arc":
            add("GR6-CURVE-DELOC-ROLE", "FAIL", cid, "missing objecttag role=deloc_arc")
        cm = _curve_mid(c)
        if cm:
            if cents is None: cents = _ring_centroids(root)
            (mx, my), pts = cm
            ok = any(math.hypot(mx-cx, my-cy) <= r for cx, cy, r in cents)
            if not ok:
                add("GR6-CURVE-DELOC-CONCAVE", "FAIL", cid, "arc not inside ring/allyl concave side")
    st = "FAIL" if any(x["severity"] == "FAIL" for x in f) else "PASS"
    return {"status": st, "crossings": nx, "findings": f}

# ---------------- selftest ----------------
def _doc(extra_frag="", extra_page="", d1="", d2=""):
    return ('<CDXML><page id="1"><fragment id="10">'
            '<n id="1" p="0 50"/><n id="2" p="100 50"/><n id="3" p="50 0"/><n id="4" p="50 100"/>'
            '<b id="20" B="1" E="2"%s/><b id="21" B="3" E="4"%s/>%s</fragment>%s</page></CDXML>'
            % (d1, d2, extra_frag, extra_page))

HEX = ('<fragment id="30">' + "".join('<n id="%d" p="%.2f %.2f"/>' % (40+i,
       200+30*math.cos(i*math.pi/3), 200+30*math.sin(i*math.pi/3)) for i in range(6)) +
       "".join('<b id="%d" B="%d" E="%d"/>' % (50+i, 40+i, 40+(i+1) % 6) for i in range(6)) + '</fragment>')

def _selftest():
    R = []
    def ck(n, c): R.append((n, bool(c))); print(("PASS " if c else "FAIL ") + n)
    root = _load(_doc())
    ck("detect crossing", len(find_crossings(root)) == 1)
    nk = _doc(extra_frag='<n id="5" p="0 0" NodeType="Nickname"><fragment id="11">'
              '<n id="6" p="0 0"/><n id="7" p="10 10"/><n id="8" p="0 10"/><n id="9" p="10 0"/>'
              '<b id="22" B="6" E="7"/><b id="23" B="8" E="9"/></fragment></n>')
    ck("skip nested Nickname", len(find_crossings(_load(nk))) == 1)
    sh = '<CDXML><fragment><n id="1" p="0 0"/><n id="2" p="10 0"/><n id="3" p="0 10"/>' \
         '<b id="5" B="1" E="2"/><b id="6" B="1" E="3"/></fragment></CDXML>'
    ck("shared atom not crossing", len(find_crossings(_load(sh))) == 0)
    out, rep = apply_crossing_halos(_doc(), z_map={"3": 1.0, "4": 1.0, "1": -1.0, "2": -1.0})
    r2 = _load(out); bd = {b.get("id"): b for b in r2.iter("b")}
    ck("z_map front/back", rep["pairs"][0]["front"] == "21" and rep["pairs"][0]["back"] == "20")
    ck("CrossingBonds on back", bd["20"].get("CrossingBonds") == "21" and not bd["21"].get("CrossingBonds"))
    ck("designed_crossing both", _has_tag(bd["20"], "designed_crossing", "1") and _has_tag(bd["21"], "designed_crossing", "1"))
    gs = list(r2.iter("graphic"))
    ck("white halo injected", len(gs) == 1 and gs[0].get("color") == "white" and gs[0].get("LineType") == "Solid" and gs[0].get("Z"))
    kids = list(r2.find(".//fragment"))
    ck("halo before front", kids.index(gs[0]) < kids.index(bd["21"]))
    _, rp = apply_crossing_halos(_doc(d1=' Display="Bold"', d2=' Display="Dash"'), mode="cdxml_crossing_only")
    ck("perspective heuristic", rp["pairs"][0]["front"] == "20" and rp["halos"] == 0)
    _, rg = apply_crossing_halos(_doc(), mode="cdxml_crossing_plus_gap")
    ck("ambiguous+gap mode", rg["ambiguous"] == 1 and rg["gaps"] == 1)
    ck("unmarked crossing FAIL", any(x["rule"] == "CAGE-CROSSING-UNMARKED" and x["severity"] == "FAIL"
                                     for x in check_cage_and_curves(_doc())["findings"]))
    ck("marked crossing PASS", check_cage_and_curves(out)["status"] == "PASS")
    good = '<curve id="90" CurvePoints="190 190 200 185 210 190"><objecttag Name="role" Value="deloc_arc"/></curve>'
    bad = '<curve id="91" ArrowheadHead="Full" CurvePoints="190 190 200 185 210 190"><objecttag Name="role" Value="deloc_arc"/></curve>'
    cg = check_cage_and_curves('<CDXML><page>' + HEX + good + '</page></CDXML>')
    ck("clean deloc arc PASS", cg["status"] == "PASS")
    cb = check_cage_and_curves('<CDXML><page>' + HEX + bad + '</page></CDXML>')
    ck("arrowhead deloc FAIL", any(x["rule"] == "GR6-CURVE-DELOC-ARROWHEAD" for x in cb["findings"]))
    nr = '<curve id="92" CurvePoints="190 190 200 185 210 190"/>'
    ck("missing role FAIL", any(x["rule"] == "GR6-CURVE-DELOC-ROLE" for x in
        check_cage_and_curves('<CDXML><page>' + HEX + nr + '</page></CDXML>')["findings"]))
    far = '<curve id="93" CurvePoints="500 500 510 495 520 500"><objecttag Name="role" Value="deloc_arc"/></curve>'
    ck("outside concave FAIL", any(x["rule"] == "GR6-CURVE-DELOC-CONCAVE" for x in
        check_cage_and_curves('<CDXML><page>' + HEX + far + '</page></CDXML>')["findings"]))
    arrow = '<curve id="94" ArrowheadHead="Full" CurvePoints="1 1 2 2 3 3"/>'
    ck("real arrow not deloc", check_cage_and_curves('<CDXML><page>' + arrow + '</page></CDXML>')["status"] == "PASS")
    n = sum(1 for _, c in R if c)
    print("%s SELFTEST: %d/%d %s" % (MOD, n, len(R), "PASS" if n == len(R) else "FAIL"))
    return 0 if n == len(R) else 1

def main(argv):
    if "--selftest" in argv:
        return _selftest()
    import json
    if len(argv) >= 2 and argv[0] == "check":
        r = check_cage_and_curves(argv[1]); print(json.dumps(r, indent=1))
        return 0 if r["status"] == "PASS" else 1
    if len(argv) >= 2 and argv[0] == "apply":
        x, r = apply_crossing_halos(argv[1], mode=argv[3] if len(argv) > 3 else "cdxml_crossing_plus_halo")
        if len(argv) > 2: open(argv[2], "w", encoding="utf-8").write(x)
        else: print(x)
        print(json.dumps(r), file=sys.stderr); return 0
    print("usage: cage_perspective_halo.py --selftest | check FILE | apply IN [OUT [MODE]]")
    return 2

if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))

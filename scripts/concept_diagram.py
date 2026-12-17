#!/usr/bin/env python3
"""concept_diagram — concept maps / 概念图, offline (networkx + matplotlib, no graphviz).

JSON spec:
{
 "title": "Jasmonate signalling",
 "layout": "hierarchical",          // hierarchical | spring | circular | shell
 "nodes": [
   {"id": "ALA", "label": "alpha-linolenic acid", "group": "substrate"},
   {"id": "JA",  "label": "jasmonic acid", "group": "hormone"}
 ],
 "edges": [
   {"src": "ALA", "dst": "JA", "label": "LOX/AOS/AOC/OPR3/b-ox"}
 ]
}
  python concept_diagram.py --spec concept.json --out concept.png
"""
import argparse, json, os, sys
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["font.family"] = "Arial Unicode MS"   # CJK + symbols
matplotlib.rcParams["axes.unicode_minus"] = False
import matplotlib.pyplot as plt
import networkx as nx

PALETTE = ["#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3",
           "#937860", "#DA8BC3", "#8C8C8C", "#CCB974", "#64B5CD"]


def hierarchical_pos(G, roots=None):
    """Simple layered layout by BFS depth (left->right)."""
    if roots is None:
        roots = [n for n in G.nodes if G.in_degree(n) == 0] or [list(G.nodes)[0]]
    depth = {}
    frontier = [(r, 0) for r in roots]
    seen = set()
    while frontier:
        n, d = frontier.pop(0)
        if n in seen:
            depth[n] = max(depth.get(n, 0), d); continue
        seen.add(n); depth[n] = d
        for s in G.successors(n):
            frontier.append((s, d + 1))
    for n in G.nodes:
        depth.setdefault(n, 0)
    cols = {}
    for n, d in depth.items():
        cols.setdefault(d, []).append(n)
    pos = {}
    for d, ns in cols.items():
        for i, n in enumerate(ns):
            pos[n] = (d * 2.6, -(i - (len(ns) - 1) / 2) * 1.8)
    return pos


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--spec", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--dpi", type=int, default=150)
    ap.add_argument("--no-pad", dest="pad", action="store_false",
                    help="v47: do NOT pad the PNG. By default its canvas is padded until all four margins are >= 28.8 pt "
                         "(the drawing rule) and the four numbers are printed; with --no-pad they are only measured and "
                         "printed. For a caller that tiles PNGs itself")
    a = ap.parse_args()
    spec = json.load(open(a.spec))

    directed = any("src" in e for e in spec.get("edges", []))
    G = nx.DiGraph() if directed else nx.Graph()
    groups = {}
    for n in spec["nodes"]:
        G.add_node(n["id"], label=n.get("label", n["id"]), group=n.get("group", ""))
        groups.setdefault(n.get("group", ""), None)
    for i, g in enumerate(groups):
        groups[g] = PALETTE[i % len(PALETTE)]
    for e in spec.get("edges", []):
        G.add_edge(e.get("src", e.get("from")), e.get("dst", e.get("to")),
                   label=e.get("label", ""))

    layout = spec.get("layout", "hierarchical")
    if layout == "hierarchical" and directed:
        pos = hierarchical_pos(G)
    elif layout == "circular":
        pos = nx.circular_layout(G)
    elif layout == "shell":
        pos = nx.shell_layout(G)
    else:
        pos = nx.spring_layout(G, seed=7, k=1.6)

    n = G.number_of_nodes()
    fig, ax = plt.subplots(figsize=(max(7, n * 1.3), max(5, n * 0.9)))
    node_colors = [groups[G.nodes[x]["group"]] for x in G.nodes]
    nx.draw_networkx_nodes(G, pos, node_color=node_colors, node_size=2600,
                           edgecolors="black", linewidths=1.2, ax=ax, alpha=0.95)
    nx.draw_networkx_labels(G, pos, labels={x: G.nodes[x]["label"] for x in G.nodes},
                            font_size=10, font_color="white", font_weight="bold", ax=ax)
    nx.draw_networkx_edges(G, pos, ax=ax, arrows=directed, arrowsize=22,
                           width=1.8, edge_color="#444444",
                           connectionstyle="arc3,rad=0.05",
                           node_size=2600, min_target_margin=18)
    elabels = {(u, v): d["label"] for u, v, d in G.edges(data=True) if d.get("label")}
    if elabels:
        nx.draw_networkx_edge_labels(G, pos, edge_labels=elabels, font_size=8.5,
                                     bbox=dict(boxstyle="round,pad=0.2", fc="white",
                                               ec="none", alpha=0.85), ax=ax)
    if spec.get("title"):
        ax.set_title(spec["title"], fontsize=15, fontweight="bold")
    if any(groups.keys()):
        from matplotlib.patches import Patch
        handles = [Patch(color=c, label=g) for g, c in groups.items() if g]
        if handles:
            ax.legend(handles=handles, loc="lower right", fontsize=9, framealpha=0.9)
    ax.axis("off")
    plt.tight_layout()
    plt.savefig(a.out, dpi=a.dpi, bbox_inches="tight")
    # v47: bbox_inches="tight" leaves 0.1 in (7.2 pt) around the drawing; the PNG states its --dpi
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import png_margin
    note = png_margin.padded_report(a.out, pad=a.pad, assume_dpi=a.dpi) if png_margin.is_png(a.out) else ""
    print(f"wrote {a.out}  ({n} nodes, {G.number_of_edges()} edges)" + (f"  {note}" if note else ""))


if __name__ == "__main__":
    main()

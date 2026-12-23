#!/usr/bin/env python3
"""Draw docs/images/placement_modes.svg and placement_modes_dark.svg.

The four sheets are built by the command line (01_build_GO.py) with COMMAND plus the placement
options of each panel, so the figure shows what a user gets. Run from any directory:

    uv run python scripts/render_placement_modes.py
"""

from __future__ import annotations

import html
import json
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from go_builder.electronic import (  # noqa: E402
    _hex_cycles_in_graph,
    _identify_pi_system,
    compute_oxidation_morphology_metrics,
)
from go_builder.model import adjacency  # noqa: E402

IMG_DIR = ROOT / "docs" / "images"

COMMAND = "--size 4 4 --oc 0.35 --priority OH epoxide carboxyl --ph 7.4 --seed 42"

PANELS = [
    ("Dispersed (Max-Min Spacing)", "--place dispersed"),
    ("Random", "--place random"),
    ("Compact Island (2 islands)", "--place island --islands 2"),
    ("Irregular Island (Lerf-Klinowski, 2 islands)", "--place irregular_island --islands 2 --branching 0.70"),
]

THEMES = {
    "light": {
        "bg": "none",
        "card_fill": "#f8fafc",
        "card_stroke": "#cbd5e1",
        "title": "#0f172a",
        "sub": "#475569",
        "lattice": "#cbd5e1",
        "ring_fill": "#10b981",
        "ring_opacity": "0.14",
        "ring_stroke": "#059669",
        "ring_stroke_op": "0.38",
        "epoxide": "#d97706",
        "oh": "#2563eb",
        "carboxyl": "#dc2626",
        "carbonyl": "#7c3aed",
        "dot_stroke": "#ffffff",
    },
    "dark": {
        "bg": "none",
        "card_fill": "#161b22",
        "card_stroke": "#30363d",
        "title": "#e6edf3",
        "sub": "#9198a1",
        "lattice": "#334155",
        "ring_fill": "#34d399",
        "ring_opacity": "0.14",
        "ring_stroke": "#34d399",
        "ring_stroke_op": "0.35",
        "epoxide": "#fbbf24",
        "oh": "#60a5fa",
        "carboxyl": "#f87171",
        "carbonyl": "#a78bfa",
        "dot_stroke": "#0d1117",
    },
}


def build_four_models() -> list[tuple[str, dict, dict]]:
    out = []
    with tempfile.TemporaryDirectory() as tmp:
        for title, options in PANELS:
            path = Path(tmp) / "sheet.json"
            path.unlink(missing_ok=True)
            subprocess.run(
                [sys.executable, str(ROOT / "01_build_GO.py"), *COMMAND.split(), *options.split(), "--out", str(path)],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            model = json.loads(path.read_text(encoding="utf-8"))
            metrics = compute_oxidation_morphology_metrics(model, compute_huckel=False)
            print(title, model["metadata"]["composition"]["group_counts"])
            out.append((title, model, metrics))
    return out


def render_svg(items: list[tuple[str, dict, dict]], theme_name: str) -> str:
    th = THEMES[theme_name]
    w, h = 920, 760
    pad_x, pad_top = 12, 10
    gap_x, gap_y = 18, 18
    legend_h = 34
    card_w = (w - 2 * pad_x - gap_x) / 2.0
    card_h = (h - pad_top - legend_h - gap_y - 8) / 2.0

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="100%" role="img" '
        'aria-label="Comparison of four graphene oxide placement modes">',
        "<style>",
        "  .panel-title { font: 600 13.5px -apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif; }",
        "  .panel-sub { font: 400 11px ui-monospace, SFMono-Regular, Menlo, monospace; }",
        "  .legend-txt { font: 500 11.5px -apple-system, BlinkMacSystemFont, 'Segoe UI', Helvetica, Arial, sans-serif; }",
        "</style>",
    ]

    for idx, (title, model, metrics) in enumerate(items):
        col = idx % 2
        row = idx // 2
        cx = pad_x + col * (card_w + gap_x)
        cy = pad_top + row * (card_h + gap_y)

        lines.append(
            f'<rect x="{cx:.1f}" y="{cy:.1f}" width="{card_w:.1f}" height="{card_h:.1f}" '
            f'rx="10" fill="{th["card_fill"]}" stroke="{th["card_stroke"]}" stroke-width="1.2"/>'
        )
        lines.append(
            f'<text x="{cx + 16:.1f}" y="{cy + 24:.1f}" class="panel-title" fill="{th["title"]}">'
            f'{html.escape(title)}</text>'
        )
        sub_txt = (
            f'clusters={metrics["n_oxidized_clusters"]}  '
            f'rings={100.0 * metrics["intact_sp2_ring_fraction"]:.0f}%  '
            f'fill={metrics["mean_domain_hull_fill_fraction"]:.2f}  '
            f'asph={metrics["mean_domain_asphericity"]:.2f}'
        )
        lines.append(
            f'<text x="{cx + 16:.1f}" y="{cy + 41:.1f}" class="panel-sub" fill="{th["sub"]}">'
            f'{html.escape(sub_txt)}</text>'
        )

        by_id = {int(a["id"]): a for a in model["atoms"]}
        bond_adj = adjacency(model)
        scaffold_ids, arom_ids, _ = _identify_pi_system(model, by_id, bond_adj)
        arom_set = set(arom_ids)
        c_adj = {
            cid: {int(n) for n, _, _ in bond_adj[cid] if n in scaffold_ids}
            for cid in scaffold_ids
        }
        sc_list = sorted(scaffold_ids)
        xs = [by_id[cid]["position"][0] for cid in sc_list]
        ys = [by_id[cid]["position"][1] for cid in sc_list]
        min_x, max_x = min(xs), max(xs)
        min_y, max_y = min(ys), max(ys)

        plot_x0 = cx + 18
        plot_y0 = cy + 52
        plot_w = card_w - 36
        plot_h = card_h - 66
        span = max(max_x - min_x, max_y - min_y, 1.0)
        scale = min(plot_w, plot_h) / span
        off_x = plot_x0 + 0.5 * (plot_w - (max_x - min_x) * scale)
        off_y = plot_y0 + 0.5 * (plot_h - (max_y - min_y) * scale)

        def proj(cid: int) -> tuple[float, float]:
            p = by_id[cid]["position"]
            px = off_x + (p[0] - min_x) * scale
            py = off_y + (max_y - p[1]) * scale
            return px, py

        # 1. Intact aromatic 6-rings (subtle graphene islands)
        total_hex = _hex_cycles_in_graph(scaffold_ids, c_adj)
        for cyc in total_hex:
            if all(v in arom_set for v in cyc):
                pts = " ".join(f"{proj(v)[0]:.1f},{proj(v)[1]:.1f}" for v in cyc)
                lines.append(
                    f'<polygon points="{pts}" fill="{th["ring_fill"]}" fill-opacity="{th["ring_opacity"]}" '
                    f'stroke="{th["ring_stroke"]}" stroke-opacity="{th["ring_stroke_op"]}" stroke-width="0.7"/>'
                )

        # 2. Scaffold C-C bonds
        bond_segs = []
        for u in sc_list:
            ux, uy = proj(u)
            for v in c_adj[u]:
                if u < v:
                    vx, vy = proj(v)
                    bond_segs.append(f"M{ux:.1f},{uy:.1f}L{vx:.1f},{vy:.1f}")
        lines.append(
            f'<path d="{"".join(bond_segs)}" stroke="{th["lattice"]}" stroke-width="1.0" fill="none" stroke-linecap="round"/>'
        )

        # 3. Functional groups (basal epoxide bridges, OH markers, edge carboxyl/carbonyl)
        for g in model["metadata"]["groups"]:
            gtype = g["type"]
            sids = [int(s) for s in g["site_ids"]]
            if gtype == "epoxide":
                x1, y1 = proj(sids[0])
                x2, y2 = proj(sids[1])
                mx, my = 0.5 * (x1 + x2), 0.5 * (y1 + y2)
                lines.append(
                    f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
                    f'stroke="{th["epoxide"]}" stroke-width="3.2" stroke-linecap="round"/>'
                )
                lines.append(
                    f'<circle cx="{mx:.1f}" cy="{my:.1f}" r="2.7" fill="{th["epoxide"]}" '
                    f'stroke="{th["dot_stroke"]}" stroke-width="0.7"/>'
                )
            elif gtype == "OH":
                gx, gy = proj(sids[0])
                lines.append(
                    f'<circle cx="{gx:.1f}" cy="{gy:.1f}" r="3.4" fill="{th["oh"]}" '
                    f'stroke="{th["dot_stroke"]}" stroke-width="0.8"/>'
                )
            elif gtype in ("COOH", "COO"):
                gx, gy = proj(sids[0])
                lines.append(
                    f'<circle cx="{gx:.1f}" cy="{gy:.1f}" r="4.0" fill="{th["carboxyl"]}" '
                    f'stroke="{th["dot_stroke"]}" stroke-width="0.9"/>'
                )
            elif gtype == "carbonyl":
                gx, gy = proj(sids[0])
                lines.append(
                    f'<circle cx="{gx:.1f}" cy="{gy:.1f}" r="3.4" fill="{th["carbonyl"]}" '
                    f'stroke="{th["dot_stroke"]}" stroke-width="0.8"/>'
                )

    # Bottom shared legend
    ly = h - 18
    legend_items = [
        ("poly", th["ring_fill"], "Intact aromatic sp\u00b2 ring"),
        ("epoxide", th["epoxide"], "Epoxide (C\u2013O\u2013C)"),
        ("oh", th["oh"], "Hydroxyl (\u2013OH)"),
        ("cbx", th["carboxyl"], "Edge carboxyl / carboxylate"),
    ]
    lx = 62
    for kind, col_hex, label in legend_items:
        if kind == "poly":
            lines.append(
                f'<rect x="{lx}" y="{ly - 9}" width="12" height="10" rx="2" '
                f'fill="{col_hex}" fill-opacity="0.30" stroke="{th["ring_stroke"]}" stroke-width="1"/>'
            )
        elif kind == "epoxide":
            lines.append(
                f'<line x1="{lx}" y1="{ly - 4}" x2="{lx + 14}" y2="{ly - 4}" stroke="{col_hex}" stroke-width="3.2" stroke-linecap="round"/>'
                f'<circle cx="{lx + 7}" cy="{ly - 4}" r="2.7" fill="{col_hex}" stroke="{th["dot_stroke"]}" stroke-width="0.7"/>'
            )
        else:
            lines.append(
                f'<circle cx="{lx + 6}" cy="{ly - 4}" r="4" fill="{col_hex}" stroke="{th["dot_stroke"]}" stroke-width="0.8"/>'
            )
        lines.append(
            f'<text x="{lx + 20}" y="{ly}" class="legend-txt" fill="{th["sub"]}">{html.escape(label)}</text>'
        )
        lx += 205

    lines.append("</svg>")
    return "\n".join(lines) + "\n"


def main() -> None:
    items = build_four_models()
    for theme, name in (("light", "placement_modes.svg"), ("dark", "placement_modes_dark.svg")):
        (IMG_DIR / name).write_text(render_svg(items, theme), encoding="utf-8")
        print(f"Wrote {(IMG_DIR / name).relative_to(ROOT)}")


if __name__ == "__main__":
    main()

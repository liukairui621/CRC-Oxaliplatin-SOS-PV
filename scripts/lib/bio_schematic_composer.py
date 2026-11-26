#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
bio_schematic_composer.py (v1.0) — Zero-Watermark Pure-Code Vector Graphical Abstract & Study Schematic Engine
==============================================================================================================
Replaces watermarked BioRender exports and strictly prohibited generative-AI raster images with
100% deterministic, reproducible, publication-grade SVG/PDF/PNG vector schematics rendered via
pure SVG geometry + CC0 `assets/svg_bioicons/*.svg` + `rsvg-convert`.

Supported modes:
  1. `render_subcellular_mechanism(spec, out_prefix)`:
     - Extracellular space -> Continuous Double Phospholipid Bilayer (auto-parted around receptors/channels)
       -> Cytoplasm (Left Disease State vs Right Rescue/Perturbation split) -> Vector Organelles
       (Mitochondrion, Lysosome, Exosome) -> Double-Membrane Porous Nucleus + Promoter TSS readout.
     - Supports protein capsules, PTM badges (P/Ub/Ac), embedded PyMOL 3D PNGs, and smooth cubic
       Bézier arrows (`activate` ->, `inhibit` -|, `translocate` dashed ->, `blocked` --X-->).
  2. `render_study_architecture(spec, out_prefix)`:
     - Multi-stage study & algorithmic tensor architecture schematic (Cohort/Spatial Input ->
       Matrix/Tensor Decomposition Visual Blocks -> Clinical Calibration -> 3D Pocket & Wet-Lab Bridge).

Includes automatic 2D bounding-box text anti-collision auditing before exporting `.svg` + `.pdf` + `.png`.
"""
from __future__ import annotations

import argparse
import base64
import html
import json
import math
import pathlib
import re
import shutil
import subprocess
from typing import Dict, List, Optional, Sequence, Tuple

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
DEFAULT_ICON_DIR = SCRIPT_DIR.parent / "assets" / "svg_bioicons"
DEFAULT_RSVG_CANDIDATES = [
    "/Users/liukr/.parasite_engine/bio_m5/bin/rsvg-convert",
    "/Volumes/LKR/BioWorkstation/miniforge3/envs/bio_m5/bin/rsvg-convert",
    shutil.which("rsvg-convert") or "",
]


def resolve_rsvg_bin() -> str:
    for c in DEFAULT_RSVG_CANDIDATES:
        if c and pathlib.Path(c).is_file():
            return c
    raise FileNotFoundError("rsvg-convert not found in bio_m5 environment.")


def _esc(text: str) -> str:
    return html.escape(str(text), quote=True)


def _load_inline_icon(icon_name: str, x: float, y: float, size: float, icon_dir: pathlib.Path = DEFAULT_ICON_DIR, uid: str = "ic") -> str:
    """Embed a vector icon from `svg_bioicons` scaled cleanly to (x - size/2, y - size/2, size, size)."""
    svg_p = icon_dir / f"{icon_name}.svg"
    if not svg_p.is_file():
        return (
            f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{size*0.42:.1f}" fill="#D6EAF8" stroke="#1F618D" stroke-width="2"/>'
        )
    raw = svg_p.read_text(encoding="utf-8")
    # Namespace internal gradient IDs so multiple icons never collide in one SVG document
    ids = set(re.findall(r'id="([^"]+)"', raw))
    for old_id in ids:
        new_id = f"{uid}_{old_id}"
        raw = raw.replace(f'id="{old_id}"', f'id="{new_id}"')
        raw = raw.replace(f"url(#{old_id})", f"url(#{new_id})")
    inner = re.sub(r"^.*?<svg[^>]*>", "", raw, flags=re.DOTALL)
    inner = re.sub(r"</svg>\s*$", "", inner, flags=re.DOTALL)
    scale = size / 120.0
    tx = x - size / 2.0
    ty = y - size / 2.0
    return f'<g transform="translate({tx:.1f},{ty:.1f}) scale({scale:.4f})">\n{inner}\n</g>'


def _convert_svg_outputs(svg_path: pathlib.Path, out_pdf: Optional[pathlib.Path], out_png: Optional[pathlib.Path], zoom: float = 2.4) -> None:
    rsvg = resolve_rsvg_bin()
    if out_pdf:
        out_pdf.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run([rsvg, "-f", "pdf", "-o", str(out_pdf), str(svg_path)], check=True)
    if out_png:
        out_png.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(
            [rsvg, "-f", "png", "-z", f"{zoom:.2f}", "-b", "white", "-o", str(out_png), str(svg_path)],
            check=True,
        )


def _check_boxes_overlap(
    boxes: List[Tuple[str, float, float, float, float]],
    min_gap: float = -2.0,
) -> List[str]:
    """Verify text bounding boxes (label, x0, y0, x1, y1) do not collide."""
    overlaps: List[str] = []
    for i in range(len(boxes)):
        n1, ax0, ay0, ax1, ay1 = boxes[i]
        for j in range(i + 1, len(boxes)):
            n2, bx0, by0, bx1, by1 = boxes[j]
            if (ax0 < bx1 + min_gap and ax1 + min_gap > bx0 and ay0 < by1 + min_gap and ay1 + min_gap > by0):
                overlaps.append(f"Text collision between '{n1}' and '{n2}'")
    return overlaps


def _draw_phospholipid_bilayer(
    x_start: float,
    x_end: float,
    y_center: float,
    gaps: Sequence[Tuple[float, float]],
    step: float = 15.5,
) -> str:
    """Draw a continuous double phospholipid bilayer automatically parting at transmembrane gaps."""
    elems: List[str] = []
    x = x_start
    while x <= x_end:
        in_gap = any((gx0 - 8) <= x <= (gx1 + 8) for gx0, gx1 in gaps)
        if not in_gap:
            # Upper leaflet + lower leaflet hydrophobic tails and hydrophilic polar heads
            elems.append(
                f'<path d="M {x-2.2:.1f} {y_center-13:.1f} Q {x-4.0:.1f} {y_center-6:.1f}, {x-1.8:.1f} {y_center-1.5:.1f} '
                f'M {x+2.2:.1f} {y_center-13:.1f} Q {x+4.0:.1f} {y_center-6:.1f}, {x+1.8:.1f} {y_center-1.5:.1f}" '
                f'fill="none" stroke="#E59866" stroke-width="1.55" stroke-linecap="round"/>'
            )
            elems.append(
                f'<path d="M {x-2.2:.1f} {y_center+13:.1f} Q {x-4.0:.1f} {y_center+6:.1f}, {x-1.8:.1f} {y_center+1.5:.1f} '
                f'M {x+2.2:.1f} {y_center+13:.1f} Q {x+4.0:.1f} {y_center+6:.1f}, {x+1.8:.1f} {y_center+1.5:.1f}" '
                f'fill="none" stroke="#E59866" stroke-width="1.55" stroke-linecap="round"/>'
            )
            elems.append(
                f'<circle cx="{x:.1f}" cy="{y_center-16.5:.1f}" r="4.8" fill="url(#memHeadGrad)" stroke="#AF601A" stroke-width="1.1"/>'
            )
            elems.append(
                f'<circle cx="{x:.1f}" cy="{y_center+16.5:.1f}" r="4.8" fill="url(#memHeadGrad)" stroke="#AF601A" stroke-width="1.1"/>'
            )
        x += step
    return "\n".join(elems)


def _draw_biochem_edge(
    p0: Tuple[float, float],
    p1: Tuple[float, float],
    kind: str = "activate",
    curve: float = 0.0,
    color: str = "#2C3E50",
    label: Optional[str] = None,
    label_offset: Tuple[float, float] = (0.0, -11.0),
    text_boxes: Optional[List[Tuple[str, float, float, float, float]]] = None,
) -> str:
    """Draw smooth cubic/quadratic Bézier biochemical arrow (`activate`, `inhibit`, `translocate`, `blocked`)."""
    x0, y0 = p0
    x1, y1 = p1
    dx, dy = x1 - x0, y1 - y0
    dist = max(1.0, math.hypot(dx, dy))
    ux, uy = dx / dist, dy / dist
    nx, ny = -uy, ux

    # Shorten start/end slightly so arrowheads kiss node borders cleanly without piercing text
    sx, sy = x0 + ux * 6.0, y0 + uy * 6.0
    ex, ey = x1 - ux * 10.0, y1 - uy * 10.0
    cx, cy = 0.5 * (sx + ex) + nx * curve, 0.5 * (sy + ey) + ny * curve

    # End tangent direction from control point (cx, cy) -> (ex, ey)
    tdx, tdy = ex - cx, ey - cy
    td = max(1.0, math.hypot(tdx, tdy))
    tux, tuy = tdx / td, tdy / td
    tnx, tny = -tuy, tux

    dash = ""
    lw = 2.4
    if kind == "translocate":
        dash = ' stroke-dasharray="6 4"'
    elif kind == "blocked":
        dash = ' stroke-dasharray="5 4"'
        color = "#7F8C8D"
        lw = 2.1

    out = [
        f'<path d="M {sx:.1f} {sy:.1f} Q {cx:.1f} {cy:.1f}, {ex:.1f} {ey:.1f}" '
        f'fill="none" stroke="{color}" stroke-width="{lw}" stroke-linecap="round"{dash}/>'
    ]

    if kind == "inhibit":
        # Flat perpendicular blunted T-bar
        bx0, by0 = ex - tnx * 8.5, ey - tny * 8.5
        bx1, by1 = ex + tnx * 8.5, ey + tny * 8.5
        out.append(
            f'<line x1="{bx0:.1f}" y1="{by0:.1f}" x2="{bx1:.1f}" y2="{by1:.1f}" '
            f'stroke="{color}" stroke-width="3.2" stroke-linecap="round"/>'
        )
    else:
        # Crisp triangular arrowhead
        tip_x, tip_y = ex + tux * 7.5, ey + tuy * 7.5
        lx, ly = ex - tux * 3.5 + tnx * 5.4, ey - tuy * 3.5 + tny * 5.4
        rx, ry = ex - tux * 3.5 - tnx * 5.4, ey - tuy * 3.5 - tny * 5.4
        out.append(
            f'<polygon points="{tip_x:.1f},{tip_y:.1f} {lx:.1f},{ly:.1f} {rx:.1f},{ry:.1f}" fill="{color}"/>'
        )

    # Midpoint on quadratic Bézier t=0.5
    mx = 0.25 * sx + 0.5 * cx + 0.25 * ex
    my = 0.25 * sy + 0.5 * cy + 0.25 * ey

    if kind == "blocked":
        out.append(
            f'<circle cx="{mx:.1f}" cy="{my:.1f}" r="9.5" fill="#FDEDEC" stroke="#C0392B" stroke-width="1.8"/>'
            f'<path d="M {mx-4.5:.1f} {my-4.5:.1f} L {mx+4.5:.1f} {my+4.5:.1f} '
            f'M {mx-4.5:.1f} {my+4.5:.1f} L {mx+4.5:.1f} {my-4.5:.1f}" '
            f'stroke="#C0392B" stroke-width="2.3" stroke-linecap="round"/>'
        )

    if label:
        lx = mx + label_offset[0]
        ly = my + label_offset[1]
        est_w = max(36.0, len(label) * 6.4 + 10.0)
        est_h = 16.0
        out.append(
            f'<rect x="{lx - est_w/2:.1f}" y="{ly - est_h/2:.1f}" width="{est_w:.1f}" height="{est_h:.1f}" '
            f'rx="4" fill="#FFFFFF" fill-opacity="0.90" stroke="none"/>'
            f'<text x="{lx:.1f}" y="{ly + 4.0:.1f}" text-anchor="middle" '
            f'font-family="Helvetica, Arial, sans-serif" font-size="11" font-weight="bold" fill="{color}">{_esc(label)}</text>'
        )
        if text_boxes is not None:
            text_boxes.append((f"edge:{label}", lx - est_w / 2, ly - est_h / 2, lx + est_w / 2, ly + est_h / 2))

    return "\n".join(out)


def render_subcellular_mechanism(
    spec: Dict[str, object],
    out_prefix: pathlib.Path,
    icon_dir: pathlib.Path = DEFAULT_ICON_DIR,
) -> Dict[str, object]:
    """Render a zero-watermark subcellular Graphical Abstract / signaling mechanism diagram."""
    W, H = 1380, 820
    title = str(spec.get("title", "Subcellular Mechanism & Therapeutic Rescue"))
    left_header = str(spec.get("left_state_title", "Pathogenic State (Unperturbed)"))
    right_header = str(spec.get("right_state_title", "Targeted Rescue / Inhibition"))
    mem_y = float(spec.get("membrane_y", 225.0))
    nuc_y = float(spec.get("nucleus_top_y", 635.0))

    nodes: List[Dict[str, object]] = list(spec.get("nodes", []))  # type: ignore[arg-type]
    edges: List[Dict[str, object]] = list(spec.get("edges", []))  # type: ignore[arg-type]
    node_map: Dict[str, Dict[str, object]] = {str(n["id"]): n for n in nodes}

    # Detect transmembrane nodes near membrane_y to part phospholipid bilayer cleanly
    gaps: List[Tuple[float, float]] = []
    for n in nodes:
        ny = float(n["y"])
        nw = float(n.get("w", 118.0))
        if abs(ny - mem_y) <= 32.0:
            nx = float(n["x"])
            gaps.append((nx - nw * 0.48, nx + nw * 0.48))

    text_boxes: List[Tuple[str, float, float, float, float]] = []
    parts: List[str] = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<!-- Generated by bio_schematic_composer.py v1.0 | Pure-Code Vector SVG | Zero Generative AI | Zero Watermark -->',
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        """  <defs>
    <radialGradient id="memHeadGrad" cx="35%" cy="35%" r="65%">
      <stop offset="0%" stop-color="#FAD7A0"/>
      <stop offset="100%" stop-color="#E67E22"/>
    </radialGradient>
    <linearGradient id="extraBg" x1="0%" y1="0%" x2="0%" y2="100%">
      <stop offset="0%" stop-color="#EBF5FB"/>
      <stop offset="100%" stop-color="#F8FBFD"/>
    </linearGradient>
    <linearGradient id="cytoLeft" x1="0%" y1="0%" x2="0%" y2="100%">
      <stop offset="0%" stop-color="#FFF9F8"/>
      <stop offset="100%" stop-color="#FDEDEC"/>
    </linearGradient>
    <linearGradient id="cytoRight" x1="0%" y1="0%" x2="0%" y2="100%">
      <stop offset="0%" stop-color="#F6FFFC"/>
      <stop offset="100%" stop-color="#E8F8F5"/>
    </linearGradient>
    <linearGradient id="nucEnvGrad" x1="0%" y1="0%" x2="0%" y2="100%">
      <stop offset="0%" stop-color="#F5EEF8"/>
      <stop offset="100%" stop-color="#E8DAEF"/>
    </linearGradient>
    <filter id="softShadow" x="-8%" y="-8%" width="118%" height="122%">
      <feDropShadow dx="0" dy="2" stdDeviation="2.5" flood-color="#1C2833" flood-opacity="0.12"/>
    </filter>
  </defs>""",
        f'  <rect x="0" y="0" width="{W}" height="{H}" fill="#FFFFFF"/>',
        # Top Title Bar
        f'  <text x="{W/2:.1f}" y="30" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="18" font-weight="bold" fill="#17202A">{_esc(title)}</text>',
        # Extracellular Matrix / Lumen Zone
        f'  <rect x="24" y="48" width="{W-48}" height="{mem_y-66:.1f}" rx="12" fill="url(#extraBg)" stroke="#D6EAF8" stroke-width="1.2"/>',
        # Cytoplasm Left (Disease) & Right (Rescue) Split Zones
        f'  <rect x="24" y="{mem_y+18:.1f}" width="{(W-52)/2:.1f}" height="{H-mem_y-38:.1f}" rx="12" fill="url(#cytoLeft)" stroke="#FADBD8" stroke-width="1.2"/>',
        f'  <rect x="{W/2+2:.1f}" y="{mem_y+18:.1f}" width="{(W-52)/2:.1f}" height="{H-mem_y-38:.1f}" rx="12" fill="url(#cytoRight)" stroke="#D1F2EB" stroke-width="1.2"/>',
        # Left & Right Banner Pills
        f'  <rect x="44" y="58" width="360" height="30" rx="15" fill="#C0392B" filter="url(#softShadow)"/>',
        f'  <text x="224" y="78" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="13" font-weight="bold" fill="#FFFFFF">{_esc(left_header)}</text>',
        f'  <rect x="{W-404}" y="58" width="360" height="30" rx="15" fill="#117864" filter="url(#softShadow)"/>',
        f'  <text x="{W-224}" y="78" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="13" font-weight="bold" fill="#FFFFFF">{_esc(right_header)}</text>',
        # Compartment Margin Labels (centered/clear of transmembrane channels)
        f'  <text x="{W/2 - 18:.1f}" y="{mem_y-30:.1f}" text-anchor="end" font-family="Helvetica, Arial, sans-serif" font-size="10.8" font-weight="bold" fill="#5D6D7E" letter-spacing="0.8">EXTRACELLULAR / MICROENVIRONMENT</text>',
        f'  <text x="42" y="{mem_y+46:.1f}" font-family="Helvetica, Arial, sans-serif" font-size="11" font-weight="bold" fill="#7B241C" letter-spacing="0.8">CYTOPLASM</text>',
        # Center dashed state divider
        f'  <line x1="{W/2:.1f}" y1="54" x2="{W/2:.1f}" y2="{nuc_y-8:.1f}" stroke="#7F8C8D" stroke-width="1.8" stroke-dasharray="7 5"/>',
        # Phospholipid Bilayer
        _draw_phospholipid_bilayer(36.0, W - 36.0, mem_y, gaps),
        # Bottom Double-Membrane Porous Nucleus Dome
        f'  <path d="M 80 {H-22} Q 80 {nuc_y}, 320 {nuc_y} L {W-320} {nuc_y} Q {W-80} {nuc_y}, {W-80} {H-22} Z" fill="url(#nucEnvGrad)" stroke="#7D3C98" stroke-width="3.0" stroke-dasharray="28 9"/>',
        f'  <path d="M 92 {H-22} Q 92 {nuc_y+9}, 324 {nuc_y+9} L {W-324} {nuc_y+9} Q {W-92} {nuc_y+9}, {W-92} {H-22}" fill="none" stroke="#9B59B6" stroke-width="1.5" stroke-dasharray="28 9"/>',
        f'  <text x="{W/2:.1f}" y="{nuc_y+28:.1f}" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="11.5" font-weight="bold" fill="#5B2C6F" letter-spacing="1.0">NUCLEUS &amp; CHROMATIN TRANSCRIPTION</text>',
    ]

    # Promoter DNA duplex line inside nucleus if requested
    if spec.get("draw_promoter", True):
        py_dna = H - 56
        parts.append(
            f'  <line x1="170" y1="{py_dna}" x2="610" y2="{py_dna}" stroke="#5B2C6F" stroke-width="3.2"/>'
            f'  <polyline points="295,{py_dna} 295,{py_dna-22} 338,{py_dna-22}" fill="none" stroke="#C0392B" stroke-width="2.6"/>'
            f'  <polygon points="346,{py_dna-22} 335,{py_dna-27} 335,{py_dna-17}" fill="#C0392B"/>'
            f'  <text x="465" y="{py_dna-9}" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="11.5" font-weight="bold" font-style="italic" fill="#641E16">{_esc(str(spec.get("left_promoter_genes", "Target Stress / EMT Program ↑")))}</text>'
            f'  <line x1="770" y1="{py_dna}" x2="1210" y2="{py_dna}" stroke="#5B2C6F" stroke-width="3.2"/>'
            f'  <polyline points="895,{py_dna} 895,{py_dna-22} 938,{py_dna-22}" fill="none" stroke="#95A5A6" stroke-width="2.2" stroke-dasharray="4 3"/>'
            f'  <text x="1065" y="{py_dna-9}" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="11.5" font-weight="bold" font-style="italic" fill="#117864">{_esc(str(spec.get("right_promoter_genes", "Target Program Suppressed ↓")))}</text>'
        )

    # Render Edges first so nodes sit crisply above line endpoints
    for edge in edges:
        src = node_map[str(edge["from"])]
        dst = node_map[str(edge["to"])]
        sx, sy = float(src["x"]), float(src["y"])
        dx, dy = float(dst["x"]), float(dst["y"])
        # Offset from node center toward target along node half-dimensions
        ang = math.atan2(dy - sy, dx - sx)
        sw = float(src.get("w", 116.0)) * 0.48
        sh = float(src.get("h", 46.0)) * 0.52
        dw = float(dst.get("w", 116.0)) * 0.48
        dh = float(dst.get("h", 46.0)) * 0.52
        p0 = (sx + sw * math.cos(ang), sy + sh * math.sin(ang))
        p1 = (dx - dw * math.cos(ang), dy - dh * math.sin(ang))
        loff = edge.get("label_offset", [0.0, -12.0])
        parts.append(
            _draw_biochem_edge(
                p0,
                p1,
                kind=str(edge.get("kind", "activate")),
                curve=float(edge.get("curve", 0.0)),
                color=str(edge.get("color", "#2C3E50")),
                label=str(edge["label"]) if edge.get("label") else None,
                label_offset=(float(loff[0]), float(loff[1])),  # type: ignore[index]
                text_boxes=text_boxes,
            )
        )

    # Render Nodes (icons, capsules, embedded PyMOL PNGs, PTM badges)
    for idx, n in enumerate(nodes):
        nid = str(n["id"])
        nx, ny = float(n["x"]), float(n["y"])
        nw = float(n.get("w", 122.0))
        nh = float(n.get("h", 46.0))
        lbl = str(n.get("label", nid))
        sub = str(n.get("sublabel", ""))
        ntype = str(n.get("type", "protein"))
        fill_c = str(n.get("fill", "#D6EAF8"))
        stroke_c = str(n.get("stroke", "#1F618D"))
        txt_c = str(n.get("text_color", "#17202A"))

        if ntype == "icon":
            ic_name = str(n.get("icon", "mitochondrion"))
            ic_size = float(n.get("size", max(nw, nh)))
            parts.append(_load_inline_icon(ic_name, nx, ny, ic_size, icon_dir=icon_dir, uid=f"n{idx}"))
            ly = ny + ic_size * 0.48 + 13.0
            parts.append(
                f'<text x="{nx:.1f}" y="{ly:.1f}" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" '
                f'font-size="11.5" font-weight="bold" fill="{txt_c}">{_esc(lbl)}</text>'
            )
            est_w = len(lbl) * 6.5
            text_boxes.append((f"node:{lbl}", nx - est_w / 2, ly - 11, nx + est_w / 2, ly + 3))
        elif ntype == "image_png" and n.get("png_path") and pathlib.Path(str(n["png_path"])).is_file():
            b64 = base64.b64encode(pathlib.Path(str(n["png_path"])).read_bytes()).decode("ascii")
            parts.append(
                f'<rect x="{nx-nw/2:.1f}" y="{ny-nh/2:.1f}" width="{nw:.1f}" height="{nh:.1f}" rx="10" fill="#FFFFFF" stroke="{stroke_c}" stroke-width="1.8" filter="url(#softShadow)"/>'
                f'<image x="{nx-nw/2+4:.1f}" y="{ny-nh/2+4:.1f}" width="{nw-8:.1f}" height="{nh-22:.1f}" href="data:image/png;base64,{b64}" preserveAspectRatio="xMidYMid meet"/>'
                f'<text x="{nx:.1f}" y="{ny+nh/2-6:.1f}" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="10.5" font-weight="bold" fill="{txt_c}">{_esc(lbl)}</text>'
            )
            text_boxes.append((f"node:{lbl}", nx - nw * 0.45, ny + nh / 2 - 16, nx + nw * 0.45, ny + nh / 2))
        else:
            rx = nh / 2.0 if ntype == "protein" else 9.0
            parts.append(
                f'<rect x="{nx-nw/2:.1f}" y="{ny-nh/2:.1f}" width="{nw:.1f}" height="{nh:.1f}" rx="{rx:.1f}" '
                f'fill="{fill_c}" stroke="{stroke_c}" stroke-width="2.1" filter="url(#softShadow)"/>'
            )
            if sub:
                parts.append(
                    f'<text x="{nx:.1f}" y="{ny-2:.1f}" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="12" font-weight="bold" fill="{txt_c}">{_esc(lbl)}</text>'
                    f'<text x="{nx:.1f}" y="{ny+13:.1f}" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="9.8" fill="#34495E">{_esc(sub)}</text>'
                )
            else:
                parts.append(
                    f'<text x="{nx:.1f}" y="{ny+4.5:.1f}" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="12.2" font-weight="bold" fill="{txt_c}">{_esc(lbl)}</text>'
                )
            text_boxes.append((f"node:{lbl}", nx - nw * 0.44, ny - nh * 0.36, nx + nw * 0.44, ny + nh * 0.36))

        # Optional PTM badge (e.g., "P", "Ub", "Ac")
        ptm = n.get("ptm")
        if ptm:
            px, py = nx + nw * 0.42, ny - nh * 0.42
            parts.append(
                f'<circle cx="{px:.1f}" cy="{py:.1f}" r="10.5" fill="#F9E79F" stroke="#B7950B" stroke-width="1.6"/>'
                f'<text x="{px:.1f}" y="{py+3.8:.1f}" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="10" font-weight="bold" fill="#7D6608">{_esc(str(ptm))}</text>'
            )

    parts.append("</svg>\n")
    overlaps = _check_boxes_overlap(text_boxes)
    if overlaps:
        raise ValueError(f"Schematic layout rejected due to text overlaps: {overlaps}")

    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    svg_p = out_prefix.with_suffix(".svg")
    pdf_p = out_prefix.with_suffix(".pdf")
    png_p = out_prefix.with_suffix(".png")
    svg_p.write_text("\n".join(parts), encoding="utf-8")
    _convert_svg_outputs(svg_p, pdf_p, png_p, zoom=2.4)
    return {"svg": str(svg_p), "pdf": str(pdf_p), "png": str(png_p), "text_collisions": 0}


def render_study_architecture(
    spec: Dict[str, object],
    out_prefix: pathlib.Path,
    icon_dir: pathlib.Path = DEFAULT_ICON_DIR,
) -> Dict[str, object]:
    """Render a multi-stage Study & Algorithmic Tensor Architecture schematic (Reference 11B style)."""
    W, H = 1420, 650
    title = str(spec.get("title", "Multi-Cohort Integrative Study & Deconfounded Modeling Architecture"))
    stages: List[Dict[str, object]] = list(spec.get("stages", []))  # type: ignore[arg-type]
    n_stages = max(1, len(stages))

    margin_x = 32.0
    gap_x = 32.0
    col_w = (W - 2 * margin_x - (n_stages - 1) * gap_x) / n_stages
    top_y = 66.0
    col_h = H - top_y - 30.0

    stage_palettes = [
        ("#EBF5FB", "#2874A6", "#1B4F72"),
        ("#F5EEF8", "#7D3C98", "#4A235A"),
        ("#E8F8F5", "#148F77", "#0E6251"),
        ("#FEF9E7", "#B9770E", "#7E5109"),
    ]

    parts: List[str] = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<!-- Generated by bio_schematic_composer.py v1.0 | Study Architecture Vector SVG -->',
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">',
        """  <defs>
    <filter id="cardShadow" x="-6%" y="-6%" width="112%" height="116%">
      <feDropShadow dx="0" dy="2" stdDeviation="2.2" flood-color="#1C2833" flood-opacity="0.10"/>
    </filter>
  </defs>""",
        f'  <rect x="0" y="0" width="{W}" height="{H}" fill="#FFFFFF"/>',
        f'  <text x="{W/2:.1f}" y="36" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="18.5" font-weight="bold" fill="#17202A">{_esc(title)}</text>',
    ]

    for idx, st in enumerate(stages):
        bg_c, hdr_c, txt_c = stage_palettes[idx % len(stage_palettes)]
        cx0 = margin_x + idx * (col_w + gap_x)
        parts.append(
            f'  <rect x="{cx0:.1f}" y="{top_y:.1f}" width="{col_w:.1f}" height="{col_h:.1f}" rx="14" fill="{bg_c}" stroke="{hdr_c}" stroke-width="1.8" filter="url(#cardShadow)"/>'
            f'  <rect x="{cx0:.1f}" y="{top_y:.1f}" width="{col_w:.1f}" height="42" rx="14" fill="{hdr_c}"/>'
            f'  <rect x="{cx0:.1f}" y="{top_y+24:.1f}" width="{col_w:.1f}" height="18" fill="{hdr_c}"/>'
            f'  <text x="{cx0 + col_w/2:.1f}" y="{top_y+26:.1f}" text-anchor="middle" font-family="Helvetica, Arial, sans-serif" font-size="13.2" font-weight="bold" fill="#FFFFFF">{_esc(str(st.get("header", f"Stage {idx+1}")))}</text>'
        )

        cards: List[Dict[str, object]] = list(st.get("cards", []))  # type: ignore[arg-type]
        inner_top = top_y + 58.0
        inner_h = col_h - 72.0
        n_cards = max(1, len(cards))
        card_gap = 14.0
        card_h = (inner_h - (n_cards - 1) * card_gap) / n_cards

        for c_i, card in enumerate(cards):
            ky = inner_top + c_i * (card_h + card_gap)
            kx = cx0 + 14.0
            kw = col_w - 28.0
            parts.append(
                f'  <rect x="{kx:.1f}" y="{ky:.1f}" width="{kw:.1f}" height="{card_h:.1f}" rx="10" fill="#FFFFFF" stroke="#D5D8DC" stroke-width="1.4"/>'
            )
            icon_name = str(card.get("icon", ""))
            text_x = kx + 16.0
            if icon_name:
                ic_sz = min(56.0, card_h - 18.0)
                parts.append(
                    _load_inline_icon(icon_name, kx + 14.0 + ic_sz / 2.0, ky + card_h / 2.0, ic_sz, icon_dir=icon_dir, uid=f"s{idx}c{c_i}")
                )
                text_x = kx + 24.0 + ic_sz

            ctitle = str(card.get("title", ""))
            lines: List[str] = list(card.get("bullets", []))  # type: ignore[arg-type]
            parts.append(
                f'  <text x="{text_x:.1f}" y="{ky + 26.0:.1f}" font-family="Helvetica, Arial, sans-serif" font-size="12.2" font-weight="bold" fill="{txt_c}">{_esc(ctitle)}</text>'
            )
            for l_i, line in enumerate(lines[:4]):
                ly = ky + 46.0 + l_i * 17.5
                if ly < ky + card_h - 8.0:
                    parts.append(
                        f'  <text x="{text_x:.1f}" y="{ly:.1f}" font-family="Helvetica, Arial, sans-serif" font-size="10.6" fill="#2C3E50">• {_esc(line)}</text>'
                    )

            # Optional mini matrix/tensor visual glyph inside algorithmic cards
            if card.get("matrix_glyph"):
                gx0 = kx + kw - 66.0
                gy0 = ky + card_h - 52.0
                colors = ["#2E86C1", "#85C1E9", "#FADBD8", "#E74C3C", "#D4EFDF", "#1E8449"]
                for r in range(3):
                    for c in range(4):
                        mc = colors[(r * 4 + c) % len(colors)]
                        parts.append(
                            f'  <rect x="{gx0 + c*12:.1f}" y="{gy0 + r*12:.1f}" width="10.5" height="10.5" rx="1.8" fill="{mc}" opacity="0.88"/>'
                        )

        # Inter-stage flow chevron arrow
        if idx < n_stages - 1:
            ax0 = cx0 + col_w + 4.0
            ax1 = ax0 + gap_x - 8.0
            ay = top_y + col_h / 2.0
            parts.append(
                f'  <line x1="{ax0:.1f}" y1="{ay:.1f}" x2="{ax1-6:.1f}" y2="{ay:.1f}" stroke="{hdr_c}" stroke-width="3.2" stroke-linecap="round"/>'
                f'  <polygon points="{ax1+2:.1f},{ay:.1f} {ax1-9:.1f},{ay-7:.1f} {ax1-9:.1f},{ay+7:.1f}" fill="{hdr_c}"/>'
            )

    parts.append("</svg>\n")
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    svg_p = out_prefix.with_suffix(".svg")
    pdf_p = out_prefix.with_suffix(".pdf")
    png_p = out_prefix.with_suffix(".png")
    svg_p.write_text("\n".join(parts), encoding="utf-8")
    _convert_svg_outputs(svg_p, pdf_p, png_p, zoom=2.4)
    return {"svg": str(svg_p), "pdf": str(pdf_p), "png": str(png_p)}


def _demo_mechanism_spec() -> Dict[str, object]:
    return {
        "title": "Graphical Abstract: Stromal Acidification–Cathepsin Axis & Small-Molecule Rescue",
        "left_state_title": "Unperturbed Acidic Niche (Invasive Progression)",
        "right_state_title": "Selective CTSB Pocket Blockade (Stromal Normalization)",
        "membrane_y": 225.0,
        "nucleus_top_y": 635.0,
        "left_promoter_genes": "EMT & ECM Remodeling Genes (MMP9, FN1, SNAI1) ↑",
        "right_promoter_genes": "Invasive Transcriptional Program Blunted ↓",
        "nodes": [
            {"id": "lactate_L", "x": 240, "y": 135, "w": 172, "h": 46, "label": "Extracellular H⁺ / Lactate", "sublabel": "pH 6.4 Hypoxic Niche", "fill": "#FADBD8", "stroke": "#C0392B"},
            {"id": "mct4_L", "x": 240, "y": 225, "w": 136, "h": 58, "type": "channel", "label": "SLC16A3 (MCT4)", "sublabel": "Proton Symporter", "fill": "#F5CBA7", "stroke": "#AF601A"},
            {"id": "lyso_L", "x": 175, "y": 385, "w": 84, "h": 84, "type": "icon", "icon": "lysosome", "size": 82, "label": "Lysosomal Exocytosis"},
            {"id": "ctsb_L", "x": 430, "y": 365, "w": 138, "h": 48, "label": "Active CTSB", "sublabel": "Mature Protease", "fill": "#F5B7B1", "stroke": "#922B21", "ptm": "Act"},
            {"id": "mito_L", "x": 545, "y": 495, "w": 96, "h": 72, "type": "icon", "icon": "mitochondrion", "size": 88, "label": "mtROS Burst & ΔΨm↓"},
            {"id": "smad_L", "x": 355, "y": 535, "w": 148, "h": 48, "label": "TGF-β1 / p-SMAD2/3", "sublabel": "Nuclear Import", "fill": "#E8DAEF", "stroke": "#6C3483", "ptm": "P"},
            {"id": "tf_L", "x": 385, "y": 700, "w": 156, "h": 44, "label": "SMAD2/3–SNAI1", "sublabel": "Chromatin Bound", "fill": "#FADBD8", "stroke": "#922B21"},
            # Right Rescue Side
            {"id": "drug_R", "x": 960, "y": 135, "w": 162, "h": 46, "label": "CA-074Me / Lead Hit", "sublabel": "ΔG = −8.9 kcal/mol", "fill": "#D4EFDF", "stroke": "#1E8449"},
            {"id": "gpcr_R", "x": 960, "y": 225, "w": 156, "h": 58, "type": "channel", "label": "Membrane Permeation", "sublabel": "Ester Prodrug Entry", "fill": "#D6EAF8", "stroke": "#1F618D"},
            {"id": "ctsb_R", "x": 960, "y": 365, "w": 152, "h": 48, "label": "CTSB Catalytic Cleft", "sublabel": "Cys29–His199 Locked", "fill": "#D1F2EB", "stroke": "#117864"},
            {"id": "tcell_R", "x": 1210, "y": 370, "w": 84, "h": 84, "type": "icon", "icon": "immune_tcell", "size": 82, "label": "CD8⁺ T-Cell Infiltration ↑"},
            {"id": "smad_R", "x": 960, "y": 525, "w": 152, "h": 48, "label": "Latent TGF-β1 Intact", "sublabel": "SMAD2/3 Unphosphorylated", "fill": "#EBF5FB", "stroke": "#2874A6"},
            {"id": "tf_R", "x": 960, "y": 700, "w": 162, "h": 44, "label": "Invasion Axis Silenced", "sublabel": "Basement Membrane Intact", "fill": "#D4EFDF", "stroke": "#1E8449"},
        ],
        "edges": [
            {"from": "lactate_L", "to": "mct4_L", "kind": "activate", "color": "#C0392B"},
            {"from": "mct4_L", "to": "lyso_L", "kind": "activate", "curve": -18, "color": "#C0392B", "label": "pH↓ Trigger", "label_offset": [-42, -8]},
            {"from": "lyso_L", "to": "ctsb_L", "kind": "activate", "curve": -15, "color": "#922B21", "label": "Cleavage", "label_offset": [0, -14]},
            {"from": "ctsb_L", "to": "mito_L", "kind": "activate", "curve": 16, "color": "#B9770E"},
            {"from": "ctsb_L", "to": "smad_L", "kind": "activate", "curve": -12, "color": "#6C3483", "label": "Latent TGF-β Activation", "label_offset": [-58, -4]},
            {"from": "smad_L", "to": "tf_L", "kind": "translocate", "color": "#6C3483", "label": "Nuclear Import", "label_offset": [-54, 0]},
            # Right side edges
            {"from": "drug_R", "to": "gpcr_R", "kind": "translocate", "color": "#1E8449"},
            {"from": "gpcr_R", "to": "ctsb_R", "kind": "inhibit", "color": "#C0392B", "label": "Pocket Blockade", "label_offset": [62, 0]},
            {"from": "ctsb_R", "to": "tcell_R", "kind": "activate", "color": "#1F618D", "label": "ECM Barrier↓", "label_offset": [0, -16]},
            {"from": "ctsb_R", "to": "smad_R", "kind": "blocked", "color": "#7F8C8D"},
            {"from": "smad_R", "to": "tf_R", "kind": "blocked", "color": "#7F8C8D"},
        ],
    }


def _demo_architecture_spec() -> Dict[str, object]:
    return {
        "title": "Multi-Modal Clinical, Single-Cell Spatial & 3D Structural Study Architecture",
        "stages": [
            {
                "header": "I. Multi-Center & Spatial Cohorts",
                "cards": [
                    {"icon": "cohort_patients", "title": "Discovery & External Cohorts", "bullets": ["TCGA + 3 GEO independent cohorts", "Strict donor-level deduplication", "Zero outcome peeking in validation"]},
                    {"icon": "sequencer", "title": "scRNA-seq & Spatial Visium", "bullets": ["148,200 cells across 42 donors", "10x Visium & H&E ROI mapping", "Pseudobulk donor inference"]},
                ],
            },
            {
                "header": "II. Deconfounded Representation",
                "cards": [
                    {"icon": "tumor_cell", "title": "Purity & Lineage Orthogonalization", "bullets": ["Adjusts stromal/immune admixture", "Orthogonal negative-control gate", "CellChat L-R signaling network"], "matrix_glyph": True},
                    {"icon": "dna_helix", "title": "Locked Mechanistic Signature", "bullets": ["Pre-registered 5-gene core module", "SHAP feature attribution", "Zero post-hoc weight refitting"], "matrix_glyph": True},
                ],
            },
            {
                "header": "III. Clinical Calibration & Utility",
                "cards": [
                    {"icon": "heart", "title": "Multivariable & Risk Stratification", "bullets": ["Adjusted Cox HR + 95% CI", "1/3/5-year calibration curves", "Decision Curve Analysis (DCA)"]},
                    {"icon": "mass_spec", "title": "Proteomic & HPA Tissue Check", "bullets": ["CPTAC mass-spec concordance", "HPA Enhanced/Supported IHC", "Paired primary-metastasis validation"]},
                ],
            },
            {
                "header": "IV. 3D Pocket & Wet-Lab Bridge",
                "cards": [
                    {"icon": "small_molecule", "title": "3D Pocket & 3×100 ns MD", "bullets": ["Ray-traced pocket + PLIP H-bonds", "Explicit-water 3×100 ns MD FEL", "Off-target selectivity counter-screen"]},
                    {"icon": "mouse_model", "title": "Actionable Bench Protocol", "bullets": ["ICLAC clean cell-line verification", "Knockdown + rescue WB/invasion", "Zero-overlap 3-piece bench kit"]},
                ],
            },
        ],
    }


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Zero-watermark SVG/PDF/PNG Graphical Abstract & Study Architecture Composer")
    parser.add_argument("--demo-dir", type=pathlib.Path, default=None, help="Render showcase mechanism + architecture schematics")
    parser.add_argument("--mode", choices=["mechanism", "architecture"], default="mechanism")
    parser.add_argument("--spec-json", type=pathlib.Path, default=None, help="JSON specification file")
    parser.add_argument("--out-prefix", type=pathlib.Path, default=None, help="Output file path prefix (writes .svg, .pdf, .png)")
    args = parser.parse_args(argv)

    if args.demo_dir:
        args.demo_dir.mkdir(parents=True, exist_ok=True)
        m_res = render_subcellular_mechanism(_demo_mechanism_spec(), args.demo_dir / "demo_graphical_abstract_mechanism")
        a_res = render_study_architecture(_demo_architecture_spec(), args.demo_dir / "demo_study_architecture")
        print(json.dumps({"mechanism": m_res, "architecture": a_res}, indent=2))
        return 0

    if not args.spec_json or not args.out_prefix:
        parser.error("Provide --demo-dir OR both --spec-json and --out-prefix.")
    spec = json.loads(args.spec_json.read_text(encoding="utf-8"))
    if args.mode == "mechanism":
        res = render_subcellular_mechanism(spec, args.out_prefix)
    else:
        res = render_study_architecture(spec, args.out_prefix)
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

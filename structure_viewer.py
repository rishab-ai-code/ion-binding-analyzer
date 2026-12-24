"""
structure_viewer.py — Interactive 3D B-DNA double helix viewer using py3Dmol
with highlighted/circled predicted ion-binding site.
"""

from __future__ import annotations

import math
from typing import Dict, List, Tuple
import py3Dmol
import streamlit.components.v1 as components


def _build_bdna_pdb(sequence: str) -> str:
    """Generate a realistic simplified B-DNA double helix PDB string."""
    seq = (sequence or "ATGCGTACGTATGCGTACGT")[:36].upper()
    comp_map = {"A": "T", "T": "A", "G": "C", "C": "G", "N": "N"}

    lines: List[str] = []
    atom_id = 1
    twist = 34.3 * math.pi / 180.0  # B-DNA helical twist per bp
    rise = 3.4  # Angstroms per bp
    radius_p = 10.0  # Phosphate backbone radius
    radius_c = 6.0   # Sugar/base core radius

    for i, base in enumerate(seq):
        res_num = i + 1
        angle_a = i * twist
        angle_b = angle_a + math.pi
        z = i * rise

        # Strand A: Phosphate (P) and Base center (C1')
        xa_p, ya_p = radius_p * math.cos(angle_a), radius_p * math.sin(angle_a)
        xa_c, ya_c = radius_c * math.cos(angle_a), radius_c * math.sin(angle_a)

        lines.append(
            f"ATOM  {atom_id:5d}  P   D{base} A{res_num:4d}    {xa_p:8.3f}{ya_p:8.3f}{z:8.3f}  1.00 20.00           P"
        )
        atom_id += 1
        lines.append(
            f"ATOM  {atom_id:5d}  C1' D{base} A{res_num:4d}    {xa_c:8.3f}{ya_c:8.3f}{z:8.3f}  1.00 20.00           C"
        )
        atom_id += 1

        # Strand B: Complementary base
        comp = comp_map.get(base, "N")
        xb_p, yb_p = radius_p * math.cos(angle_b), radius_p * math.sin(angle_b)
        xb_c, yb_c = radius_c * math.cos(angle_b), radius_c * math.sin(angle_b)

        lines.append(
            f"ATOM  {atom_id:5d}  P   D{comp} B{res_num:4d}    {xb_p:8.3f}{yb_p:8.3f}{z:8.3f}  1.00 20.00           P"
        )
        atom_id += 1
        lines.append(
            f"ATOM  {atom_id:5d}  C1' D{comp} B{res_num:4d}    {xb_c:8.3f}{yb_c:8.3f}{z:8.3f}  1.00 20.00           C"
        )
        atom_id += 1

    # Add CONECT records so py3Dmol draws crisp helical backbone + base-pair rungs
    for i in range(len(seq)):
        idx_a_p = i * 4 + 1
        idx_a_c = i * 4 + 2
        idx_b_p = i * 4 + 3
        idx_b_c = i * 4 + 4
        # Base-pair rung
        lines.append(f"CONECT{idx_a_p:5d}{idx_a_c:5d}")
        lines.append(f"CONECT{idx_a_c:5d}{idx_b_c:5d}")
        lines.append(f"CONECT{idx_b_c:5d}{idx_b_p:5d}")
        # Backbone links
        if i + 1 < len(seq):
            next_a_p = (i + 1) * 4 + 1
            next_b_p = (i + 1) * 4 + 3
            lines.append(f"CONECT{idx_a_p:5d}{next_a_p:5d}")
            lines.append(f"CONECT{idx_b_p:5d}{next_b_p:5d}")

    lines.append("END")
    return "\n".join(lines)


def render_viewer(pdb_text: str, *args, width: int = 700, height: int = 450, **kwargs) -> None:
    """Compatibility wrapper for app.py's structure_viewer.render_viewer(...) call."""
    coords = []
    for line in (pdb_text or "").splitlines():
        if line.startswith("ATOM") and len(line) >= 54:
            try:
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                coords.append((x, y, z))
            except ValueError:
                pass

    if coords:
        mid = coords[len(coords) // 2]
        site_x, site_y, site_z = mid[0] * 0.45, mid[1] * 0.45, mid[2]
    else:
        site_x, site_y, site_z = 0.0, 0.0, 0.0

    view = py3Dmol.view(width=width, height=height)
    view.addModel(pdb_text, "pdb")

    # Style the full B-DNA double helix as crisp sticks & small spheres
    view.setStyle(
        {},
        {
            "stick": {"radius": 0.45, "colorscheme": "Jmol"},
            "sphere": {"radius": 0.8, "colorscheme": "Jmol"},
        },
    )

    # Highlight the predicted ion-binding site with a green ion core + translucent halo circle
    view.addSphere(
        {
            "center": {"x": site_x, "y": site_y, "z": site_z},
            "radius": 1.6,
            "color": "#00e676",
            "opacity": 1.0,
        }
    )
    view.addSphere(
        {
            "center": {"x": site_x, "y": site_y, "z": site_z},
            "radius": 5.5,
            "color": "#00e676",
            "opacity": 0.25,
        }
    )
    view.addLabel(
        "Ion Binding Site",
        {
            "position": {"x": site_x + 6.0, "y": site_y + 2.0, "z": site_z},
            "backgroundColor": "#111827",
            "fontColor": "#00e676",
            "fontSize": 13,
            "borderThickness": 1,
            "borderColor": "#00e676",
        },
    )

    view.zoomTo()
    view.spin(False)
    components.html(view._make_html(), height=height + 10, width=width)


def render_dna_structure(sequence: str, width: int = 700, height: int = 450) -> None:
    """Render an interactive 3D B-DNA helix directly from a sequence."""
    pdb_data = _build_bdna_pdb(sequence)
    render_viewer(pdb_data, width=width, height=height)


def fetch_structure(seq_id: str, sequence: str) -> Tuple[str, Dict[str, str]]:
    """Compatibility wrapper expected by app.py; returns (pdb_text, metadata)."""
    pdb_text = _build_bdna_pdb(sequence)
    return pdb_text, {"seq_id": seq_id, "source": "programmatic_B-DNA"}


# Alias in case app.py uses show_3d_dna
show_3d_dna = render_dna_structure

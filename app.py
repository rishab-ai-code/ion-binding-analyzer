"""
app.py — IonBindingAnalyzer: DNA Ionic Binding & Biophysical Analysis App.

Batch DNA sequence analysis, 3D structure generation, and ion-binding prediction.
Free, open-source, zero API keys required.
"""

from __future__ import annotations

import io
from typing import List, Tuple

import pandas as pd
import streamlit as st

import bio_utils
import ncbi_client
import structure_viewer

# ---------------------------------------------------------------------------
# Page configuration
# ---------------------------------------------------------------------------

st.set_page_config(
    page_title="IonBindingAnalyzer | DNA Ionic Binding & Biophysical Analysis",
    page_icon="🧬",
    layout="wide",
    initial_sidebar_state="expanded",
)

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

TARGET_IONS: List[str] = [
    "All Ions (Monovalent & Divalent)",
    "K+ / Potassium",
    "Na+ / Sodium",
    "Mg2+ / Magnesium",
    "Ca2+ / Calcium",
]

MAX_SEQUENCES: int = 1_000

# ---------------------------------------------------------------------------
# Session state initialization
# ---------------------------------------------------------------------------

if "sequences" not in st.session_state:
    st.session_state.sequences: List[Tuple[str, str]] = []
if "analysis_results" not in st.session_state:
    st.session_state.analysis_results = None

# ---------------------------------------------------------------------------
# Sidebar — analysis settings & sample loader
# ---------------------------------------------------------------------------

with st.sidebar:
    st.header("⚙️ DNA Analysis Settings")
    selected_ions = st.multiselect(
        "Target ion(s) to screen",
        options=TARGET_IONS,
        default=["All Ions (Monovalent & Divalent)"],
        help="Select monovalent (K+, Na+) or divalent (Mg2+, Ca2+) target ions.",
    )

    st.divider()
    st.markdown("### 🧪 Quick Load Benchmarks")
    if st.button("Load 5 Benchmark Classes", help="Load G-rich, AT-rich, poly-tract, GC-rich, and control sequences."):
        sample_path = "sample_sequences.fasta"
        try:
            with open(sample_path, "r", encoding="utf-8") as f:
                sample_content = f.read()
            st.session_state.sequences = bio_utils.parse_fasta(sample_content, MAX_SEQUENCES)
            st.session_state.analysis_results = None
            st.success(f"Loaded {len(st.session_state.sequences)} benchmark DNA sequences!")
            st.rerun()
        except FileNotFoundError:
            st.warning("sample_sequences.fasta not found.")

    st.divider()
    st.markdown(f"### Batch Limit: up to {MAX_SEQUENCES:,} sequences")
    st.caption("IonBindingAnalyzer • DNA Edition • Free & open-source")
    st.sidebar.caption(
        "Data sources: Poisson-Boltzmann electrostatic potential, G4 motif algorithms, and programmatic B-DNA builders."
    )

# ---------------------------------------------------------------------------
# Main UI
# ---------------------------------------------------------------------------

st.title("🧬 IonBindingAnalyzer: DNA Edition")
st.markdown(
    """
Batch DNA sequence analysis, minor-groove electrostatic potential estimation,
G-quadruplex (G4) monovalent/divalent ion screening, and 3D B-DNA structure modeling.
    """
)

tab_upload, tab_paste = st.tabs(["📁 Upload FASTA", "✏️ Paste Sequences"])

parsed_inputs: List[Tuple[str, str]] = []

with tab_upload:
    uploaded_file = file_uploader = st.file_uploader(
        "Upload a multi-FASTA DNA file (.fasta, .fa, .fna, .txt)",
        type=["fasta", "fa", "fna", "txt"],
    )
    if uploaded_file is not None:
        try:
            file_text = uploaded_file.read().decode("utf-8")
            parsed_inputs = bio_utils.parse_fasta(file_text, MAX_SEQUENCES)
            st.success(f"Successfully parsed {len(parsed_inputs)} DNA sequence(s) from '{uploaded_file.name}'.")
        except Exception as exc:
            st.error(f"Error reading file: {exc}")

with tab_paste:
    pasted_text = st.text_area(
        "Paste DNA FASTA sequences here",
        height=200,
        placeholder=(
            ">G_rich_telomere\n"
            "GGGTTAGGGTTAGGGTTAGGG\n"
            ">AT_rich_region\n"
            "AAAAATTTTTAAAAAATTTTT"
        ),
    )
    if pasted_text:
        parsed_inputs = bio_utils.parse_fasta(pasted_text, MAX_SEQUENCES)
        st.info(f"Detected {len(parsed_inputs)} DNA sequence(s) in pasted text.")

if parsed_inputs:
    st.session_state.sequences = parsed_inputs
    if st.session_state.analysis_results is not None and len(st.session_state.analysis_results) != len(parsed_inputs):
        st.session_state.analysis_results = None

# ---------------------------------------------------------------------------
# Sequence preview table
# ---------------------------------------------------------------------------

st.subheader("📋 Loaded DNA Sequences Preview")

if st.session_state.sequences:
    preview_data = []
    for idx, (seq_id, raw_seq) in enumerate(st.session_state.sequences[:20]):
        props = bio_utils.compute_dna_properties(raw_seq)
        preview_data.append({
            "#": idx + 1,
            "Sequence ID": seq_id,
            "Length (bp)": props["length"],
            "GC Content (%)": props["gc_content"],
            "Melting Temp (°C)": props["melting_temp"],
            "G4 Motif": props["g4_motif"],
            "Preview (50 chars)": raw_seq[:50] + ("..." if len(raw_seq) > 50 else ""),
        })
    st.dataframe(preview_data, use_container_width=True, hide_index=True)
    if len(st.session_state.sequences) > 20:
        st.caption(f"Showing first 20 of {len(st.session_state.sequences)} sequences.")
else:
    st.info("No sequences loaded yet. Upload a FASTA file, paste sequences, or load benchmark classes from the sidebar.")

# ---------------------------------------------------------------------------
# Run Analysis Button & Pipeline
# ---------------------------------------------------------------------------

st.divider()

col_btn1, col_btn2 = st.columns([1, 4])
with col_btn1:
    run_analysis = st.button(
        "🚀 Run DNA Ionic Analysis",
        type="primary",
        disabled=not st.session_state.sequences,
    )

if run_analysis:
    with st.spinner("Analyzing DNA sequences: computing GC %, Tm, G4 motifs, electrostatic potential, and groove width..."):
        progress_bar = st.progress(0.0)
        total_seqs = len(st.session_state.sequences)
        analysis_records = []

        for idx, (seq_id, raw_seq) in enumerate(st.session_state.sequences):
            base_info = bio_utils.analyze_sequence_record(seq_id, raw_seq)
            client_info = ncbi_client.analyze_single_sequence(
                seq_id, base_info["dna_sequence"], selected_ions
            )

            record = {
                "Sequence ID": seq_id,
                "Length (bp)": base_info["length"],
                "GC Content (%)": base_info["gc_content"],
                "Melting Temp (°C)": base_info["melting_temp"],
                "Net Charge": base_info["net_charge"],
                "G4 Motif": base_info["g4_motif"],
                "A/T Tracts": base_info["at_tracts"],
                "Matched Target Ion": client_info["matched_ion"],
                "Binding Domain / Feature": client_info["conserved_domains"],
                "Minor Groove Width": client_info["minor_groove_width"],
                "Electrostatic Potential": client_info["electrostatic_potential"],
                "Binding Free Energy (ΔG)": client_info["binding_free_energy"],
                "Model Confidence": client_info["model_confidence"],
                "Predicted Binding Sites": client_info["predicted_binding_residues"],
                "_binding_residue_list": client_info["binding_residue_list"],
                "DNA Sequence": base_info["dna_sequence"],
            }
            analysis_records.append(record)
            progress_bar.progress((idx + 1) / total_seqs)

        st.session_state.analysis_results = analysis_records
        st.success(f"Successfully completed DNA analysis for {total_seqs} sequence(s)!")

# ---------------------------------------------------------------------------
# Results display & exports
# ---------------------------------------------------------------------------

if st.session_state.analysis_results:
    st.divider()
    st.subheader("📊 DNA Ionic Binding Results Table")

    results_df = pd.DataFrame(st.session_state.analysis_results)
    display_df = results_df.drop(columns=["_binding_residue_list", "DNA Sequence"], errors="ignore")

    st.dataframe(display_df, use_container_width=True)

    # Export buttons
    col_exp1, col_exp2, col_exp3 = st.columns(3)

    csv_data = display_df.to_csv(index=False).encode("utf-8")
    with col_exp1:
        st.download_button(
            "📥 Download CSV Report",
            data=csv_data,
            file_name="dna_ion_binding_results.csv",
            mime="text/csv",
        )

    excel_buffer = io.BytesIO()
    with pd.ExcelWriter(excel_buffer, engine="openpyxl") as writer:
        display_df.to_excel(writer, index=False, sheet_name="DNA_Ion_Binding")
    excel_data = excel_buffer.getvalue()

    with col_exp2:
        st.download_button(
            "📥 Download Excel Report",
            data=excel_data,
            file_name="dna_ion_binding_results.xlsx",
            mime="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
        )

    # ---------------------------------------------------------------------------
    # 3D Structure Viewer section
    # ---------------------------------------------------------------------------
    st.divider()
    st.subheader("🔬 Interactive 3D B-DNA Structure & Ion-Binding Viewer")

    seq_ids = [r["Sequence ID"] for r in st.session_state.analysis_results]
    selected_seq_id = st.selectbox("Select DNA sequence to inspect in 3D", options=seq_ids)

    if selected_seq_id:
        selected_record = next(r for r in st.session_state.analysis_results if r["Sequence ID"] == selected_seq_id)
        
        col_info1, col_info2 = st.columns([1, 1])
        with col_info1:
            st.markdown(f"**Sequence ID:** `{selected_record['Sequence ID']}`")
            st.markdown(f"**Matched Ion(s):** {selected_record['Matched Target Ion']}")
            st.markdown(f"**Binding Feature:** {selected_record['Binding Domain / Feature']}")
        with col_info2:
            st.markdown(f"**Minor Groove Width:** {selected_record['Minor Groove Width']}")
            st.markdown(f"**Electrostatic Potential:** {selected_record['Electrostatic Potential']}")

        with st.spinner(f"Generating 3D B-DNA structure for {selected_seq_id}..."):
            pdb_text, _ = structure_viewer.fetch_structure(selected_seq_id, selected_record["DNA Sequence"])

        if pdb_text:
            st.markdown("*(B-DNA duplex backbone colored by spectrum; predicted ion-binding bases highlighted in green spheres)*")
            structure_viewer.render_viewer(
                pdb_text,
                binding_residues=selected_record["_binding_residue_list"],
                height=500,
            )
        else:
            st.warning("Could not generate 3D structure for this sequence.")

# ---------------------------------------------------------------------------
# Footer
# ---------------------------------------------------------------------------

st.divider()
st.caption(
    "IonBindingAnalyzer (DNA Edition) • Built with Streamlit, Biopython, pandas, & py3Dmol. "
    "Free and open-source bioinformatics software."
)

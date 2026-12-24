[README.md](https://github.com/user-attachments/files/36815656/README.md)
# IonBindingAnalyzer

An interactive, browser-based bioinformatics web tool built with Python and Streamlit for batch DNA/protein sequence analysis, metal-ion binding prediction, physicochemical profiling, and 3D structure visualization.

## Features
* **Batch FASTA parsing & auto-detection:** Accepts multi-FASTA DNA or protein inputs (pasted or uploaded), automatically detects sequence type, and translates DNA sequences into protein sequences using Biopython.
* **Physicochemical profiling:** Computes sequence length, molecular weight (Da), isoelectric point (pI), and GRAVY hydropathy score via `Bio.SeqUtils.ProtParam`.
* **Ion-binding & conserved domain prediction:** Queries the NCBI Batch CD-Search API (`bwrpsb.cgi`) to identify conserved domains and predicted metal-ion binding residues (supporting filtering by ions such as Cu²⁺, Zn²⁺, Fe²⁺/Fe³⁺, Mg²⁺, Ca²⁺, and Mn²⁺), with local motif fallback when synthetic sequences lack database hits.
* **Interactive 3D structure viewer:** Fetches protein structures from AlphaFold DB / RCSB PDB and renders them directly in the app using `py3Dmol`, highlighting predicted binding residues as sticks and spheres.
* **Exportable results:** Outputs a searchable results table with one-click CSV export containing all calculated metrics, domain annotations, binding residues, E-values, bit scores, and structure links.

## Tech Stack
* **Frontend / Web App:** Streamlit
* **Bioinformatics:** Biopython (`Bio.Seq`, `Bio.SeqUtils.ProtParam`)
* **Data Handling:** Pandas, Requests
* **3D Visualization:** `py3Dmol`
* **External APIs:** NCBI Batch CD-Search API, AlphaFold DB, RCSB PDB

## Project Files
* `app.py` — Main Streamlit application and UI wiring
* `bio_utils.py` — FASTA parsing, DNA-to-protein translation, and physicochemical calculations
* `ncbi_client.py` — NCBI Batch CD-Search integration and ion-binding domain matching
* `structure_viewer.py` — AlphaFold/PDB fetching and interactive `py3Dmol` rendering
* `requirements.txt` — Python dependencies for local or cloud deployment
* `sample_sequences.fasta` — Sample FASTA sequences for quick testing

## Running Locally
```bash
pip install -r requirements.txt
streamlit run app.py
```

## Credits & Acknowledgments
This project relies on publicly available bioinformatics databases and open-source tools:

* **NCBI Conserved Domain Database (CDD) / Batch CD-Search API:** Domain annotation and conserved-site searches are powered by the [NCBI Batch CD-Search API](https://www.ncbi.nlm.nih.gov/Structure/bwrpsb/bwrpsb.cgi) provided by the National Center for Biotechnology Information (National Library of Medicine, NIH).
* **AlphaFold Protein Structure Database:** Predicted 3D protein structures are retrieved from [AlphaFold DB](https://alphafold.ebi.ac.uk/) (EMBL-EBI / Google DeepMind).
* **RCSB Protein Data Bank (PDB):** Experimental 3D protein structures are fetched from the [RCSB PDB](https://www.rcsb.org/).
* **Open-Source Software:** Built with [Streamlit](https://streamlit.io/), [Biopython](https://biopython.org/), [Pandas](https://pandas.pydata.org/), [Requests](https://requests.readthedocs.io/), and [py3Dmol](https://3dmol.org/).

*Disclaimer: This tool is an independent student prototype and is not affiliated with, maintained by, or endorsed by NCBI, the U.S. Government, EMBL-EBI, Google DeepMind, or RCSB PDB.*
## Author
Built by **Rishab Agarwal** ([@rishab-ai-code](https://github.com/rishab-ai-code)).

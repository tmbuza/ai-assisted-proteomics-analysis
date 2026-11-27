# Input provenance

The synthetic dataset is fictional and generated with seed 2711. Its truth table is separate from inferential inputs.

The public subset derives from DEP UbiLength and UbiLength_ExpDesign at commit 5e854380f98ce97dbc8cc7c860b44f2d9c2fa642. See ubiquitin/source-record.json for exact URLs and SHA256 checksums. The script validates those checksums when recreating inputs.

Original study: Zhang et al. 2017, DOI 10.1016/j.molcel.2017.01.004; ProteomeXchange PXD004185. DEP's data and design documentation identify the LFQ columns and experimental replicate labels. The supplied design table does not establish the biological independence of those replicates, so inference is explicitly exploratory and conditional.

Preparation removes reverse, potential-contaminant and site-only flags, retains stable source-row IDs and complete accession groups, selects Ubi4/Ctrl, and converts source zero LFQ values to missing. No further normalization occurs in preparation. The input abundance tables are linear, not logged.

Data source links:
- https://bioc-release.r-universe.dev/DEP/doc/manual.html
- https://bioc.r-universe.dev/DEP/doc/DEP.html
- https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD004185

DEP package license: Artistic-2.0. Original data attribution is retained; see THIRD-PARTY-NOTICES.md. Raw source caches are excluded from the deliverable and Git.

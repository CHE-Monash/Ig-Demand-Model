# Licence for data and outputs

The code in this repository (`*.R`, `*.do`) is licensed under the MIT License; see `LICENSE`.

Everything else under `analyses/` (the input files, such as `parameters.csv`, `estimates.csv`, the patient counts, and the tables and figures in each `output/` folder) and the documentation are licensed under the Creative Commons Attribution 4.0 International License (CC BY 4.0), https://creativecommons.org/licenses/by/4.0/. You may share and adapt them for any purpose provided you give appropriate credit; please cite the relevant article and this repository (`CITATION.cff`).

Two inputs are aggregates derived from sources that are not themselves open:

- `analyses/myeloma-novel-therapies/patients_myeloma_model.csv` and `upstream/patient_counts_point.csv` beside it are outputs of the Monash Myeloma Model (https://github.com/CHE-Monash/Myeloma-Model), which is source-available under the PolyForm Noncommercial License 1.0.0. That licence governs the model, not these counts.
- The registry values in `analyses/myeloma-novel-therapies/parameters.csv` and `estimates.csv` are aggregates of the Australia and New Zealand Myeloma and Related Diseases Registry (MRDR). The individual-level records are not public; access is by application to the MRDR Steering Committee (https://www.mrdr.net.au/).

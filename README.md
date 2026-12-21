# Ig Demand Model

Models of demand for immunoglobulin in Australia, from the Centre for Health Economics, Monash University.

Each analysis is self-contained in its own folder under `analyses/`, with its code, inputs, outputs and a README explaining how to run it.

| Analysis | What it estimates | Article |
|---|---|---|
| [`analyses/myeloma-novel-therapies/`](analyses/myeloma-novel-therapies/) | Additional immunoglobulin required by BCMA-directed bispecific antibodies and CAR T-cell therapy for multiple myeloma, 2027 to 2036, in grams and dollars, with scenarios for earlier listing, universal prophylaxis and belantamab mafodotin | Irving A, Wight J, Kamel K, et al. *Forecasting immunoglobulin demand and costs from bispecific antibodies and CAR T-cell therapy in myeloma* |

The repository currently holds this one analysis.

## Requirements

R, with no packages. The reported run of the myeloma analysis used R 4.5.2. Two Stata scripts document how aggregate inputs were extracted from sources that are not public; they are not needed to run the model.

## Related

Patient numbers for the myeloma analysis come from the [Monash Myeloma Model](https://github.com/CHE-Monash/Myeloma-Model).

## Licence and citation

Code is under the MIT License (`LICENSE`). Inputs, outputs and documentation are under CC BY 4.0 (`LICENSE-DATA.md`). To cite the repository, see `CITATION.cff`; please also cite the article for the analysis you use.

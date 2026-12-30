# From River to Soil — data and analysis code

Data and analysis scripts supporting the manuscript:

> **From River to Soil: Seasonal Contrast and Cation Fractionation in a Floodplain Cacao System, Lower Tocantins, Pará**
> Luan Daniel Silva Ferreira, Leonardo Corrêa Cordeiro, José Francisco Berrêdo da Silva, Maria do Perpétuo Socorro Progene Vilhena, Oscar Victor Cardenas Alegria, Rommel Thiago Jucá Ramos, Christiene Rafaela Lucas de Matos, Marcos Paulo Alves de Sousa
> Submitted to *Journal of South American Earth Sciences*.

**Version 1.0.3.** The changes since version 1.0.2 are listed at the end of this file.

The study integrates three compartments of the lower Tocantins River (Pará, Brazil): river water sampled hourly through tidal cycles at two stations in two seasons, soil chemistry from six cacao-cultivating floodplain islands, and the genetic potential for cation transport obtained by shotgun metagenomics of those islands.

---

## Repository layout

```
data/       five data files (described below)
scripts/    five analysis scripts and one figure script (described below)
outputs/    created when the scripts run; not distributed
```

## Data files (`data/`)

| File | Rows | What it holds |
|---|---|---|
| `01_water_51_samples.csv` | 51 | Hourly surface-water samples, two stations, two campaigns, 15 retained variables. |
| `02_soil_chemistry_6islands_2depths.csv` | 12 | Soil chemical attributes, 6 islands × 2 depths (0–10 and 10–20 cm). |
| `03_spearman_correlations_105_pairs.csv` | 105 | Spearman correlations between the 15 water constituents, on the pooled set (n = 51) and within each campaign, with p values and Benjamini-Hochberg q values. |
| `04_guild_composition_curated_COG2024.csv` | 66 | Composition of the cation transport groups: COG identifier, functional category, gene, curated COG-2024 description and detection in the metagenomes. |
| `05_COG_abundance_matrix_by_island.csv` | 2746 | Abundance matrix, 2746 orthologous groups × 6 islands, in copies per million. |

### Island codes

All data files use the same field codes, and the scripts join soil and metagenome data by code.

| Code | Island |
|---|---|
| P1 | Angapijó |
| P2 | Conceição |
| P3 | Santana |
| P4 | Santaninha |
| P5 | São Joaquim |
| P6 | Tauaré |

### Water stations

| `Ponto` | `est` | Manuscript | Position |
|---|---|---|---|
| Ponto 1 | J (*jusante*) | D, downstream | 2°34'40.5" S, 49°30'52" W, about 1.1 km from the urban center of Mocajuba |
| Ponto 2 | M (*montante*) | U, upstream | 2°39'52.3" S, 49°40'58" W, narrowest segment of the reach |

### `01_water_51_samples.csv`

| Column | Description | Unit |
|---|---|---|
| `Ponto` | Station, as named in the primary source | — |
| `camp` | Campaign: C1 = July 2022 (less rainy season); C2 = April 2023 (rainy season) | — |
| `h` | Hourly sample within the 13-hour tidal cycle (0 = first sample); used to pair the stations | — |
| `Na`, `K`, `Ca`, `Mg` | Dissolved cations (ICP-MS, USEPA 6020 A, filtered 0.45 µm) | µmol L⁻¹ |
| `Mn`, `Cu`, `Ba`, `Zn`, `Sr` | Dissolved metals (ICP-MS, USEPA 6020 A, filtered 0.45 µm) | µmol L⁻¹ |
| `SO4`, `Cl` | Sulfate and chloride (ion chromatography, USEPA 9056 A / 300.1) | µmol L⁻¹ |
| `H4SiO4` | Dissolved silicic acid, converted from `SiO2_mgL` (× 1000 / 60.08) | µmol L⁻¹ |
| `SiO2_mgL` | Dissolved silica as reported by the laboratory (SMWW 4500-SiO₂ C) | mg L⁻¹ as SiO₂ |
| `Dureza` | Total hardness (SMWW 2340 B / USEPA 6020 A) | mg L⁻¹ as CaCO₃ |
| `Alcalinidade` | Total alkalinity (SMWW 2320 B / 4500-CO₂ D) | mg L⁻¹ as CaCO₃ |
| `COT` | Total organic carbon (SMWW 5310 B, unfiltered sample) | mg L⁻¹ |
| `est` | Station code: J = downstream; M = upstream | — |

Values below the limit of quantification are recorded as 0, with no imputation. The two empty cells are the excluded anion records (see "Corrections relative to the primary source").

### `02_soil_chemistry_6islands_2depths.csv`

| Column | Description | Unit |
|---|---|---|
| `ilha` | Island code (P1–P6) | — |
| `nome_ilha` | Island name | — |
| `prof` | Depth | cm |
| `pH` | pH in water (1:2.5) | — |
| `MO` | Organic matter | g kg⁻¹ |
| `N` | Total nitrogen | g kg⁻¹ |
| `P` | Available phosphorus (Mehlich-1) | mg kg⁻¹ |
| `Ca`, `Mg` | Exchangeable Ca²⁺ and Mg²⁺ (1 mol L⁻¹ KCl) | cmolc kg⁻¹ |
| `K`, `Na` | K⁺ and Na⁺ (Mehlich-1) | cmolc kg⁻¹ |
| `Acidez` | Potential acidity, H+Al (0.5 mol L⁻¹ calcium acetate, pH 7.0) | cmolc kg⁻¹ |
| `S` | Sum of bases (SB) | cmolc kg⁻¹ |
| `CTC` | Cation exchange capacity at pH 7.0 (CEC) | cmolc kg⁻¹ |
| `V` | Base saturation | % |
| `Fe`, `Mn`, `Cu`, `Zn` | Micronutrients (Mehlich-1) | mg kg⁻¹ |

Exchangeable aluminium is not included (see "A note on the soil data").

### `03_spearman_correlations_105_pairs.csv`

`par` (pair of variables); `rho` and `p` on the pooled set; `rho_C1`, `p_C1`, `rho_C2` and `p_C2` within each campaign; `q`, `q_C1` and `q_C2`, Benjamini-Hochberg adjusted over the 105 pairs of each set. Variable names as in `01_water_51_samples.csv`.

### `04_guild_composition_curated_COG2024.csv`

`guilda` (group), `COG`, `categoria` (COG functional category), `gene`, `descricao` (curated COG-2024 description) and `detected` (`True` if the group occurs in `05_COG_abundance_matrix_by_island.csv`). Groups: `K_captacao` (K⁺ uptake), `K_regulatorio` (K⁺ regulatory components), `K_efluxo` (K⁺ efflux), `Mg_captacao` (Mg²⁺ uptake), `Mg_homeostase` (Mg²⁺ homeostasis), `Na_homeostase` (Na⁺ homeostasis) and `Fe_captacao` (Fe acquisition). The four guilds analysed in the manuscript are K⁺ uptake, Mg²⁺ uptake, Na⁺ homeostasis and Fe acquisition.

### `05_COG_abundance_matrix_by_island.csv`

`COG` and one column per island code (P1–P6), in copies per million (CPM) of the reads with a functional identifier.

## Corrections relative to the primary source

The water data come from Cordeiro LC (2024), *Fatores naturais e antrópicos que interferem na qualidade da água do rio Tocantins, trecho Baião-Mocajuba (PA)*, MSc dissertation, Universidade Federal do Pará. The distributed file includes the corrections described in the manuscript (Section 2.2):

1. Sulfate of 687.07 µmol L⁻¹ (campaign C1): excluded, as the source reports a maximum of 77.04.
2. Chloride of 817.98 µmol L⁻¹ (campaign C1): excluded, as the source reports a maximum of 70.52.
3. Organic carbon of 21.00 mg L⁻¹ (campaign C2): treated as below the limit of quantification.
4. Dissolved iron: removed, as it was below the limit of quantification (0.100 mg L⁻¹) in all C1 samples.
5. Organic carbon: named total organic carbon, since only the aliquot for metals was filtered.
6. Silicic acid: converted from mg L⁻¹ (as SiO₂) to µmol L⁻¹; the reported values are kept in `SiO2_mgL`.

Copper values are those of Table 5 of the source, which reports copper inconsistently between its tables; the manuscript treats the copper result as unconfirmed (Section 4.4).

## Scripts (`scripts/`)

| Script | What it does | Manuscript |
|---|---|---|
| `10_dados.py` | Checks the water dataset and the corrections above | Section 2.2 |
| `11_agua_final.py` | Detection percentages, intratidal CV, station contrasts (paired Wilcoxon with Benjamini-Hochberg correction) and campaign contrasts (Cliff's delta) | Tables 1, 3 and 4 |
| `12_pca_corr.py` | Principal component analysis and pooled versus within-campaign correlations | Section 3.3, Fig. 4, file 03 |
| `20_solo.py` | Soil attributes, molar ratios, apparent selectivities and Gapon coefficient | Tables 5, 6 and 7 |
| `30_guildas.py` | Guild assembly, abundances and exact p values by complete enumeration | Table 8, Fig. 6 |
| `40_figuras.py` | Draws Figs. 2 to 6 as vector PDF files (186 mm wide, font embedded) from `data/` and from the tables written by the scripts above; run it last | Figs. 2–6 |

Fig. 1 (map of the study area) was made in a GIS and is not drawn by these scripts.

## Reproducing the analyses

```bash
python -m pip install pandas numpy scipy matplotlib
python scripts/10_dados.py
python scripts/11_agua_final.py
python scripts/12_pca_corr.py
python scripts/20_solo.py
python scripts/30_guildas.py
python scripts/40_figuras.py
```

The scripts find `data/` from their own location and write their results to `outputs/`. Tested with Python 3.13.18, pandas 3.0.5, numpy 2.5.3, scipy 1.18.1 and matplotlib 3.11.2 (figures in `outputs/figures/`). Key values printed, as reported in the manuscript:

- `11_agua_final.py`: 30 station comparisons, 6 with p < 0.05, smallest q = 0.239; 8 of 15 variables with |δ| ≥ 0.474.
- `12_pca_corr.py`: first and second components with 40.8% and 20.7% of the variance (14 variables); 49 of 105 pairs change sign within a campaign.
- `20_solo.py`: water molar ratios as the ratio between campaign medians (Ca/Mg 1.213 in C1 and 1.497 in C2; Table 7); Ca/K enrichment from water to soil 3.9- to 19.9-fold; Na/K reduction from water to soil 1.9- to 16.3-fold; soil Ca/Mg 12.9% to 31.0% below that of water; Gapon coefficient 2.53 to 15.39 (L mol⁻¹)^0.5; apparent selectivity 0.690 to 0.871 (Ca/Mg) and 1.9 to 16.3 (K/Na).
- `30_guildas.py`: guild–soil Spearman ρ = 0.657 (K), 0.377 (Mg), 0.029 (Na) and −0.771 (Fe), none significant.

## A note on the soil data

The soil chemistry comes from a single consolidated analytical record, without the bench readings behind it. Two consequences are stated in the manuscript and repeated here so that anyone reusing these data is aware of them:

1. Exchangeable aluminium is not included because, across all units, the recorded value is a fixed multiple of the calcium content, with a residual smaller than the decimal place to which results were reported. The column was derived, not independently measured.
2. The between-island dispersion of calcium and magnesium in this record is very low and should be treated as indicative, not as an estimate of real variability between islands. The conclusions of the manuscript rest on order-of-magnitude contrasts (3.9–19.9× in Ca/K between water and soil), which are unaffected.

## Raw sequencing reads

Raw reads are deposited in the Sequence Read Archive (SRA) of the National Center for Biotechnology Information (NCBI) under BioProject **PRJNA1224407**. They are not duplicated here.

## Genetic heritage

Access to genetic heritage was registered in the Brazilian National System for the Management of Genetic Heritage and Associated Traditional Knowledge (SisGen) under number A2AD73B, in accordance with Law No. 13,123/2015.

## License

The data in `data/` are licensed under the Creative Commons Attribution 4.0 International License (CC BY 4.0; see `LICENSE-DATA.md`). The code in `scripts/` is licensed under the MIT License (see `LICENSE`).

## How to cite

Please cite the article and this repository:

Ferreira LDS, Cordeiro LC, Berrêdo da Silva JF, Vilhena MPSP, Cardenas Alegria OV, Ramos RTJ, Matos CRL, Sousa MPA (2026) From River to Soil — data and analysis code (version 1.0.3). Zenodo. https://doi.org/10.5281/zenodo.23674471

The DOI above covers all versions of this repository and always resolves to the latest one; the DOI of each version is shown on its Zenodo page.

## Changes since version 1.0.2

- Files organized in `data/` and `scripts/`; the scripts find the data by paths relative to the repository and write their results to `outputs/`.
- `01_water_51_samples.csv`: silicic acid (`H4SiO4`) given in µmol L⁻¹, as in the manuscript; the values reported by the laboratory are kept in the new column `SiO2_mgL`.
- `02_soil_chemistry_6islands_2depths.csv`: the exchangeable aluminium column, derived from calcium, was removed; island codes written as P1–P6.
- `04_guild_composition_curated_COG2024.csv`: new `detected` column.
- Island codes in this README corrected; version 1.0.2 listed P1 Angapijó, P2 Conceição, P3 Santana and P4 Santaninha. The data files already used the correct codes.
- `20_solo.py`: water molar ratios given as the ratio between the campaign medians, as in Table 7; version 1.0.2 gave the median of the sample-by-sample ratios (Ca/Mg 1.179 instead of 1.213 in C1).
- Added `scripts/40_figuras.py` (Figs. 2–6), the licenses (`LICENSE`, `LICENSE-DATA.md`), `CITATION.cff` and `.zenodo.json`.

The results of the manuscript are unchanged.

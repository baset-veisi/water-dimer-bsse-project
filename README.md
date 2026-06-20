# Water Dimer BSSE Study with ORCA

This repository contains the final project notebook for a reduced computational study of **basis-set superposition error (BSSE)** in the water dimer, $(\mathrm{H}_2\mathrm{O})_2$, using ORCA calculations and Python post-processing.

The project is inspired by the work of **Plumley and Dannenberg** on functional/basis-set behavior for hydrogen bonding in the water dimer, and uses the high-level **Klopper et al.** equilibrium benchmark as the main reference scale for the gas-phase water-dimer binding energy and geometry.

The central goal is not to reproduce the entire literature benchmark survey, but to build a compact and interpretable ORCA workflow showing how basis-set choice, diffuse functions, counterpoise correction, dispersion correction, and implicit solvation affect the optimized geometry and interaction energy of the water dimer.

---

## Start here

The main report is the Jupyter notebook:

```text
notebook/MMM_final_project_Baset.ipynb
```

This notebook contains the full project narrative, calculations, tables, plots, geometry analysis, literature comparisons, and final conclusions.

A reviewer should normally start by opening this notebook and reading it in order. The notebook is written as a self-contained report.

---

## Project question

The project studies the interaction energy

```text
E_int = E_dimer - 2 E_monomer
```

and the corresponding positive binding energy

```text
D_e = -E_int
```

for the water dimer.

The main computational issue is **basis-set superposition error**. In a finite basis set, each monomer can artificially use basis functions centered on the other monomer. This lowers the dimer energy too much and leads to overbinding. The project therefore compares:

```text
uncorrected interaction energy
```

with

```text
counterpoise single-point corrected interaction energy
```

abbreviated in the notebook as **CP-SP**.

---

## Main calculations

The main gas-phase sequence is labeled **M1--M7**.

| Block | Model                 | Purpose                                                 |
| ----- | --------------------- | ------------------------------------------------------- |
| M1    | B3LYP/G / 6-31G(d,p)  | Small polarized Pople basis; strong BSSE expected       |
| M2    | B3LYP/G / 6-31+G(d,p) | Adds diffuse functions to the Pople basis               |
| M3    | B3LYP/G / def2-SVP    | Compact def2 double-zeta basis                          |
| M4    | B3LYP/G / def2-TZVP   | Central practical gas-phase baseline                    |
| M5    | B3LYP/G / def2-TZVPD  | Diffuse triple-zeta def2 basis                          |
| M6    | RI-MP2 / def2-TZVP    | Method comparison at the same orbital basis level as M4 |
| M7    | B3LYP/G / aug-cc-pVTZ | Large augmented Dunning-type basis                      |

Two additional model extensions are included:

| Block | Model                             | Purpose                                                       |
| ----- | --------------------------------- | ------------------------------------------------------------- |
| X1    | B3LYP/G-D3BJ / def2-TZVP          | Tests the effect of adding dispersion correction              |
| X2    | B3LYP/G / def2-TZVP + CPCM(Water) | Tests the effect of an implicit polarizable water environment |

The X1 and X2 calculations should not be interpreted as direct members of the gas-phase basis-set ladder. They are model-extension tests.

---

## Repository structure

The repository is organized as follows:

```text
water_dimer_bsse_project/
│
├── notebook/
│   └── MMM_final_project_Baset.ipynb
│
├── figures/
│   └── dimer/
│       └── Avogadro-rendered optimized dimer geometries
│
├── src/
│   └── orca_project_parser.py
│
├── orca_inout/
│   └── orca_mmm_project_calculations/
│       └── ORCA input/output files, if included
│
├── README.md
└── .gitignore
```

Depending on the submitted version, large ORCA binary/intermediate files may be excluded from version control. Literature PDFs are not included in the repository.

---

## What to read in the notebook

The notebook is organized as a report. The most important sections are:

| Section                    | Content                                                                   |
| -------------------------- | ------------------------------------------------------------------------- |
| Introduction               | Scientific motivation: hydrogen bonding, water dimer, BSSE                |
| Computational protocol     | Definition of interaction energy, CP-SP correction, and ORCA workflow     |
| Calculation setup          | Description of M1--M7, X1, and X2                                         |
| Geometry results           | O...O and H...O distances, comparison with Klopper and Plumley-Dannenberg |
| Avogadro visualization     | Qualitative verification of optimized water-dimer geometries              |
| Interaction-energy results | Uncorrected and CP-SP binding energies                                    |
| Counterpoise diagnostics   | Interpretation of BSSE trends and CP-SP shifts                            |
| Concluding remarks         | Final interpretation and limitations                                      |

The most important numerical results are in the geometry and interaction-energy tables. The most important conceptual discussion is in the sections interpreting the trends between M1--M7 and the model extensions X1/X2.

---

## Main results in short

The project reproduces the expected qualitative behavior of BSSE in the water dimer.

Small or compact basis sets can strongly overbind the dimer before counterpoise correction. This is especially visible in M1 and M3, where the CP-SP shifts are large.

Adding diffuse functions and increasing basis-set flexibility reduce the CP-SP correction. This is visible from M1 to M2, from M3 to M4, and from M4 to M5/M7.

M4, B3LYP/G/def2-TZVP, gives the closest CP-SP binding energy to the high-level gas-phase benchmark. However, this agreement is interpreted cautiously, because M4 still has a moderate CP-SP correction and may benefit from error cancellation.

M5 and M7 have almost negligible CP-SP shifts, meaning that BSSE is largely removed. However, they underbind relative to the high-level benchmark, showing that once BSSE is reduced, the remaining error is mainly due to the electronic-structure model itself.

X1, with D3BJ dispersion, increases the binding energy relative to M4. This is consistent with the added attractive dispersion contribution. The CP-SP shift remains similar to M4 because the basis set is unchanged.

X2, with CPCM(Water), changes the physical environment and should not be compared directly with the gas-phase benchmark. Its CP-SP behavior is model-dependent and should not be interpreted as a clean gas-phase BSSE diagnostic.

All optimized geometries remain qualitatively normal single-hydrogen-bonded water dimers.

---

## How to run the notebook

The notebook can be opened directly in JupyterLab or Jupyter Notebook.

From the project root:

```bash
jupyter lab notebook/MMM_final_project_Baset.ipynb
```

or:

```bash
jupyter notebook notebook/MMM_final_project_Baset.ipynb
```

The notebook is designed to work from either the project root or the `notebook/` directory, but the final tested workflow assumes the repository structure shown above.

If the notebook is executed from scratch, the ORCA output files and the helper parser script must be present in the expected folders.

---

## Python requirements

The notebook uses standard scientific Python packages:

```text
pandas
numpy
matplotlib
IPython
pathlib
```

The ORCA calculations themselves are not run inside the notebook. The notebook parses and analyzes ORCA output files that were already generated.

---

## ORCA calculations

The ORCA calculations used in the project include:

1. isolated water monomer optimization,
2. water dimer optimization,
3. counterpoise fragment A single-point calculation with ghost atoms,
4. counterpoise fragment B single-point calculation with ghost atoms.

This workflow allows the notebook to compute both uncorrected and CP-SP interaction energies.

The CP-SP protocol corrects the energy at the ordinary optimized dimer geometry. It is not the same as CP-OPT, where the geometry is optimized on the counterpoise-corrected potential-energy surface.

---

## Figures

The `figures/dimer/` directory contains Avogadro-rendered images of optimized dimer geometries. These figures are used for qualitative visualization only. The numerical geometry values in the notebook are computed directly from optimized Cartesian coordinates.

---

## Literature and references

The notebook discusses values from the Plumley-Dannenberg water-dimer study and the Klopper high-level benchmark. Literature PDFs are not included in the repository, but the notebook reports the relevant reference values used for comparison.

---

## Notes on excluded files

The `.gitignore` excludes files that are not suitable for version control, such as:

```text
.ipynb_checkpoints/
__pycache__/
.DS_Store
.idea/
papers/
large ORCA binary/intermediate files
```

The `papers/` directory is excluded because it may contain copyrighted literature PDFs.

---

## Author

Baset Veisi Tabar
Molecular Modeling of Materials final project
Politecnico di Milano


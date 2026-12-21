# QCAJam

Qualitative Comparative Analysis (QCA) of crisp and fuzzy sets in [jamovi](https://www.jamovi.org), built on the R package [QCA](https://cran.r-project.org/package=QCA).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25458874.svg)](https://doi.org/10.5281/zenodo.25458874)

Version 0.9.1 (beta). Please check important results against another QCA tool before publishing them.

## Analyses

| Analysis | What it does |
|---|---|
| **QCA calibration** | Direct calibration of a variable into crisp or fuzzy set scores (new variable), with a plot and the number of cases on each side of the crossover. |
| **QCA necessity** | Consistency, coverage and relevance (RoN) of each condition and its negation; optional panel data diagnostics. |
| **QCA sufficiency and minimization** | Truth table, complex, parsimonious and intermediate solutions, model ambiguity, Fiss configuration table, deviant cases, optional panel data diagnostics and chart of the configurations over time. |
| **QCA robustness** | Changes of calibration (Var1), consistency cut-off (Var2) and minimum number of cases (Var3), each compared with the initial solution and, optionally, combined. |

### Sufficiency and minimization

- Consistency, PRI and frequency cut-offs; negated outcome; case labels.
- Directional expectations for the intermediate solution.
- When several solutions fit the data equally well: prime implicant chart, list of the possible solutions with their fit and two robustness indices, choice of the prime implicants to keep, optional row dominance (as in fsQCA).
- Optional configuration table in the notation of Fiss (2011), with core and peripheral conditions.
- Optional table of the **deviant cases** of each solution (Schneider & Rohlfing 2013): deviant in consistency (in kind or in degree) and deviant in coverage, with an option to keep only deviance in kind.
- Optional panel data diagnostics and chart of the configurations over time (see below).

### Panel data (necessity and sufficiency)

For data with one row per case and period (for example firms observed over several years), the **Panel data** sub-menu of **QCA necessity** and **QCA sufficiency** adds the diagnostics of García-Castro & Ariño (2016):

- The case and the period are two variables, or one column split at a separator (such as `id1-2012`).
- Pooled consistency and coverage, plus consistency and coverage **by period** (between) and **by case** (within).
- Distances, adjusted for the number of periods or cases, that tell whether the relation varies across periods (time effects) or across cases (case effects). They are given for each configuration and for the whole solution (sufficiency), or for each condition and its negation (necessity).
- Missing values remove only the affected rows, so unbalanced panels are supported. The truth table and the minimization still use all the rows pooled.

In **QCA sufficiency**, with the Fiss table, an optional **chart of the number of cases per configuration and period** shows how the configurations evolve over time (a case counts for a configuration when its membership exceeds 0.5), with the figures in a table. The variants of one configuration (1a, 1b) can be merged into a single line.

## Installation

QCAJam is not in the jamovi library yet. To install it from a `.jmo` file: open jamovi, choose **Modules** (the `+` button), **jamovi library**, **Sideload**, and select the file.

To build it from the sources, with R and the [jmvtools](https://dev.jamovi.org) package:

```r
jmvtools::install()
```

## Data

- Conditions and outcome are set membership scores between 0 and 1. Use **QCA calibration** first for raw variables.
- Names of the conditions and of the outcome must start with a letter and contain only letters without accents, digits, `.`, `_` or `-` (no space or symbol): QCA writes the solutions as expressions. Rename the variables in jamovi otherwise; the module says which ones.
- Cases with a missing value on a variable of the analysis are left out, and listed under the results.

## Example

[`data/lipset_fuzzy.csv`](data/lipset_fuzzy.csv) holds the fuzzy version of Lipset's data on the survival of democracy in 18 European countries between the wars, exported from the `LF` dataset of the QCA package.

**Source of the data.** The indicators come from Lipset (1959), as used and calibrated in Rihoux and De Meur (2009) and Ragin (2009). The file reproduces the `LF` dataset distributed with the QCA package (Dușa), licensed under GPL (>= 3).

- Lipset, S. M. (1959). Some social requisites of democracy: Economic development and political legitimacy. *American Political Science Review, 53*(1), 69-105.
- Rihoux, B., & De Meur, G. (2009). Crisp-set Qualitative Comparative Analysis (csQCA). In B. Rihoux & C. C. Ragin (Eds.), *Configurational comparative methods* (pp. 33-68). Sage.
- Ragin, C. C. (2009). Qualitative Comparative Analysis using fuzzy sets (fsQCA). In B. Rihoux & C. C. Ragin (Eds.), *Configurational comparative methods* (pp. 87-121). Sage.

Outcome: `SURV` (survival of democracy). Conditions: `DEV`, `URB`, `LIT`, `IND`, `STB`. Case labels: `Country`.

**Necessity** (default thresholds: consistency 0.9, coverage 0.6, RoN 0.6): `STB` is flagged as necessary (`LIT` has a consistency of 0.99 but a RoN of only 0.51).

**Sufficiency** (default cut-offs: consistency 0.8, PRI 0.5, 1 case):

| Solution | Result | Consistency | Coverage |
|---|---|---|---|
| Complex | `DEV*URB*LIT*IND*STB + DEV*~URB*LIT*~IND*STB` | 0.870 | 0.658 |
| Parsimonious | `DEV*~IND + URB*STB` | 0.850 | 0.714 |

`*` means "and", `+` means "or", `~` means "absent".

## References

- Dușa, A. (2019). *QCA with R. A comprehensive resource*. Springer.
- Oana, I.-E., & Schneider, C. Q. (2021). A robustness test protocol for applied QCA: Theory and R software application. *Sociological Methods & Research*. https://doi.org/10.1177/00491241211036158
- Oana, I.-E., Schneider, C. Q., & Thomann, E. (2021). *Qualitative Comparative Analysis using R: A beginner's guide*. Cambridge University Press.
- García-Castro, R., & Ariño, M. A. (2016). A general approach to panel data set-theoretic research. *Journal of Advances in Management Sciences & Information Systems, 2*. https://doi.org/10.6000/2371-1647.2016.02.06
- Schneider, C. Q., & Rohlfing, I. (2013). Combining QCA and process tracing in set-theoretic multi-method research. *Sociological Methods & Research, 42*(4), 559-597. https://doi.org/10.1177/0049124113481341
- Fiss, P. C. (2011). Building better causal theories: A fuzzy set approach to typologies in organization research. *Academy of Management Journal, 54*(2), 393-420.
- Ragin, C. C. (2008). *Redesigning social inquiry: Fuzzy sets and beyond*. University of Chicago Press.
- Baumgartner, M., & Thiem, A. (2017). Model ambiguities in configurational comparative research. *Sociological Methods & Research, 46*(4), 954-987.
- Parkkinen, V.-P., & Baumgartner, M. (2023). Robustness and model selection in configurational causal modeling. *Sociological Methods & Research, 52*(1), 176-208.

## How to cite

If you use QCAJam in your work, please cite it:

> Brion, S. (2026). *QCAJam: Qualitative Comparative Analysis (QCA) for jamovi* (version 0.9.1) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25477157

The DOI above is that of version 0.9.1; the DOI [10.5281/zenodo.25458874](https://doi.org/10.5281/zenodo.25458874) always points to the latest version. GitHub also offers the ready-made reference (BibTeX, APA) in the *Cite this repository* box, built from [CITATION.cff](CITATION.cff).

QCAJam computes everything with the R package **QCA**, so please cite it as well (Dușa 2019, listed above). Cite Oana & Schneider (2021) when you report the robustness analysis, García-Castro & Ariño (2016) for the panel data diagnostics, Fiss (2011) for the configuration table and Schneider & Rohlfing (2013) for deviant cases.

## Author and licence

Sébastien Brion (sebastienbrion@etik.com).

Licence: GPL (>= 3).

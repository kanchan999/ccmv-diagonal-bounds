# Diagonal Lower Bounds for Cardinality-Constrained Portfolio Optimization: Scaling, Reweighting, and Computational Trade-offs

**Anup · Yogesh Kumar · Namita Srivastava · Kanchan Rajwar**

This repository contains the MATLAB implementation, benchmark data, recorded
results and Python scripts for studying how diagonal lower bounds affect
branch-and-bound search for cardinality-constrained portfolios with short selling.

[Download all files](https://github.com/kanchan999/ccmv-diagonal-bounds/archive/refs/tags/paper.zip) · [Read the supplement](generated/ESM_1.pdf) · [Reproduce the results](docs/REPRODUCING.md)

The [paper archive](https://github.com/kanchan999/ccmv-diagonal-bounds/releases/tag/paper)
contains all files needed to check the reported calculations, including the
[root diagnostics](scripts/check_root_diagnostics.py), the supplementary flowchart
and the recorded solver outputs described in [Evidence coverage](docs/EVIDENCE.md).

## Citation

```bibtex
@misc{AnupKumarSrivastavaRajwar2026,
  author = {Anup and Yogesh Kumar and Namita Srivastava and Kanchan Rajwar},
  title = {Diagonal Lower Bounds for Cardinality-Constrained Portfolio Optimization: Scaling, Reweighting, and Computational Trade-offs},
  year = {2026},
  howpublished = {Research software and recorded results},
  url = {https://github.com/kanchan999/ccmv-diagonal-bounds/tree/paper}
}
```

The branch-and-bound framework and benchmark data originate from Xu, Tang,
Yiu, and Peng. Cite both their [paper](https://doi.org/10.1287/ijoc.2022.0344)
and [archived code](https://doi.org/10.1287/ijoc.2022.0344.cd).
Their repository is [INFORMSJoC/2022.0344](https://github.com/INFORMSJoC/2022.0344).
See [provenance and licensing](THIRD_PARTY_NOTICES.md).

## What this repository contains

| Directory | Contents |
|---|---|
| `src/custom/` | M1-M4 implementation and the supplied experiment drivers |
| `src/commercial/` | Unrestricted-weight indicator models and CPLEX/Gurobi drivers |
| `src/*/data/` | Original benchmark files in the relative locations expected by the drivers |
| `results/` | Preserved per-run data, summaries, and available additional-target CPLEX logs |
| `scripts/` | Verify recorded results and regenerate tables and figures without solvers |
| `generated/` | Tables, supplement source (`ESM_1.tex`), figure PDFs/PNGs, and plotted values |
| `docs/` | Execution instructions, evidence limits, provenance, and release checks |
| `third_party/xu/` | Upstream attribution, license, and reference README |

## Reproduce tables and figures without optimization

With Python 3.10 or newer, from the repository root:

```sh
python3 -m pip install -r requirements.txt
python3 scripts/verify_results.py
python3 scripts/regenerate_tables.py
python3 scripts/make_figures.py
python3 scripts/make_reweighting_effect.py
python3 scripts/make_supplement_figures.py
python3 scripts/check_root_structure.py
python3 scripts/check_root_diagnostics.py
python3 scripts/verify_esm.py
```

| Script | Output |
|---|---|
| `make_figures.py` | Main-paper Figures 2, 4 and 5 |
| `make_reweighting_effect.py` | Main-paper Figure 3 and the values in Table 4 |
| `make_supplement_figures.py` | Main-paper Figure 1 and supplement Figures S2-S5 (S1 is drawn in `ESM_1.tex`) |
| `check_root_structure.py` | Irreducibility and sign-balance checks at the root |
| `check_root_diagnostics.py` | Covariance entries, accepted scaling shares, root multipliers, and ranking stability |
| `verify_esm.py` | Compares the tables in `ESM_1.tex` with the regenerated ones |

`verify_results.py` and `regenerate_tables.py` use only the Python standard
library. Results are written under `generated/`; preserved observations are
not overwritten. CSV files give the plotted values of main-paper Figures 2-5.
To build the supplement, run `pdflatex ESM_1.tex` twice in `generated/`.
These commands do not invoke MATLAB, Gurobi, or CPLEX.

## Algorithms and experimental interpretation

M1 uses the reference diagonal. M2 uniformly enlarges it when the numerical
test accepts; M3 computes a positive weighted diagonal. M4 applies the same
enlargement procedure to that weighted diagonal. Scaling considers only
`0 < f < 1` and accepts after a floating-point Cholesky test; failure retains
the starting diagonal. Weight construction is a finite heuristic.

The 216-run campaign has three repetitions per configuration and mode.
On the 17 commonly completed configurations, M4 reduces geometric-mean
node count by 41.5% but increases the geometric mean of median times by 52.4%.
On the 100-stock panel, adding reweighting to scaling (M4 versus M2) reduces
node counts by 27.3% and optimization time by 12.6% in geometric mean.
Across the other fourteen configurations, the same change raises time by 10.5%.
The baseline ranking uses reference-diagonal scores, but the multipliers
depend on the mode, so the resulting trees can differ.

The separate 144-run M1/M4 campaign uses one thread, matching commercial
thread settings. Its objectives and node counts agree with the original
records at reported precision. This observation is not a guarantee across
machines, libraries, or floating-point implementations. Commercial timings
are single observations. Root bounds are not final timeout bounds, matching
incumbents are not proof of commercial optimality, and numerical acceptance
is not interval-certified pruning. See [evidence scope](docs/EVIDENCE.md).

## Run the algorithms

See [the reproduction guide](docs/REPRODUCING.md) for precise commands and time scopes.
The reference environment was Windows 11, Intel Xeon Silver 4214R,
MATLAB R2023a, CPLEX 22.2.0.0 Community, and Gurobi 13.0.3.
Custom searches require MATLAB Optimization Toolbox (`quadprog`).
Commercial runs require separately installed and licensed CPLEX and Gurobi;
their binaries or licenses are not included.

Use a fresh MATLAB session for each source folder. Add only the relevant source folder to the MATLAB path because
the two implementations use some of the same function names. The paper's custom timing results come from
`src/custom/exp2_solve.m`, not the optional custom adapter in the commercial
driver. No new benchmark execution is required to inspect this release.

## License

Distributed under GPL-3.0. See [LICENSE](LICENSE) and
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md). Original attribution is
preserved. The upstream implementation must not be presented as wholly
new code by the extension authors. Source provenance and retained-file
hashes are recorded for audit.

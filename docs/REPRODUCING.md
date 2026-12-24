# Reproduction instructions

The archive includes the original experimental records. To reproduce the tables and figures without running the solvers, follow the [Python instructions](../README.md#reproduce-tables-and-figures-without-optimization). Copy the repository to a working directory if you
intend to execute long-running MATLAB jobs.

## Recorded environment and scopes

- Windows 11; Intel Xeon Silver 4214R; MATLAB R2023a Update 6.
- Original four-mode, tolerance and additional-target custom campaigns:
  MATLAB computational thread cap 24; branch-and-bound control is serial.
- Custom commercial-comparison campaign: thread cap 1, M1 and M4,
  8 stock configurations, 3 targets, 3 repetitions (144 runs).
- CPLEX 22.2.0.0 Community executable and Gurobi 13.0.3 MATLAB API:
  one thread, seed 0, relative/absolute MIP gap targets zero,
  feasibility/integrality tolerances 1e-8, 1800-second limit.
- Custom optimization time excludes data loading/moment computation.
  CPLEX SolverTime and Gurobi Runtime exclude wrapper/process overhead.
  WallTime remains a separate field. The timing scopes are not identical kernels.

## Custom experiments

Start a clean MATLAB session with Optimization Toolbox installed. Set its
Current Folder to `src/custom`, then run individual commands as needed:

```matlab
addpath(pwd)
global MULT_TOL
MULT_TOL = 0.1;
run_experiment2(struct('Threads',24,'OutStem','reproduced_exp2'));
run_experiment3(struct('Threads',24,'OutStem','reproduced_exp3'));
MULT_TOL = 0.1;
run_experiment4(struct('OutStem','reproduced_exp4'));
run_experiment5a(struct('Threads',24,'OutStem','reproduced_exp5a'));
run_threadmatched_custom(struct('OutStem','reproduced_custom_1thread'));
```

Each command starts a potentially long campaign; they are not all needed
to reproduce a particular table. Some drivers change MATLAB's thread cap
and global variables without restoring them. Prefer a fresh session per
campaign. Root-construction timing in Experiment 4 does not record a thread
cap and is not an end-to-end solver comparison.

| Existing records | Driver | Paper content |
|---|---|---|
| `exp2_runs.csv` (216 rows) | `run_experiment2` | Four-mode tables, scaling counters, Figures 2 and 3 |
| `exp3_runs.csv` (64 rows) | `run_experiment3` | Multiplier-tolerance sensitivity |
| `exp4_root_diagonals.csv` (90 rows) | `run_experiment4` | Common-pool root table and Figure 4 |
| `exp5a_runs.csv` (64 rows) | `run_experiment5a` | Original additional-target custom campaign |
| `custom_1thread_runs.csv` (144 rows) | `run_threadmatched_custom` | Thread-matched custom medians and Figure 5 |

Default custom datasets are loaded from this folder's `data/` directory.
The loader keeps stock-return columns and drops non-return columns; input
units and targets are not rescaled. No general reproducibility claim across
MATLAB/Octave or hardware platforms is made.

## Commercial experiments

In a separate MATLAB session, configure Gurobi's MATLAB API using the vendor's
`gurobi_setup` routine, then set Current Folder to `src/commercial`.
CPLEX is invoked through its executable; a CPLEX MATLAB connector is not needed.

```matlab
addpath(pwd)
cplexExe = 'C:\path\to\cplex.exe'; % replace with your installed executable
[T, folder] = rerun_commercial_comparisons(cplexExe, ...
    struct('Stage','full','RunOurs',false));
[Tadditional, additionalFolder] = run_commercial_targetreturn(cplexExe, ...
    struct('Stage','full','RunOurs',false));
```

These wrappers perform their tiny signed-weight model check before the
stock campaign and stop on installation/model-check failure. The commercial
formulation has unrestricted signed weights and cardinality indicators;
there is no unit weight cap or arbitrary finite big-M. Outputs go to new
timestamped directories. The first command uses b=0.1; the second uses
b=0.05 and b=0.15. Each has an 1800-second limit per stock solve.

The optional `RunOurs` branch in this commercial driver is not the source
of the final paper's M1/M4 timings. Use `run_threadmatched_custom` above for
those timings. Do not put `src/custom` and `src/commercial` simultaneously
on the MATLAB path.

## Post-processing only

From the repository root, run the eight Python commands in the [README](../README.md#reproduce-tables-and-figures-without-optimization).
The validation checks preserved-file hashes, recorded campaign counts,
single-thread versus original objectives/nodes, and the 48 custom medians.
This verification uses the stored records and does not certify every pruning decision.

`generated/tables/` contains LaTeX fragments and statistics.
`generated/figures/` contains vector PDFs and preview PNGs, with plotted values
for the main-paper figures. `generated/ESM_1.tex` is the source of the
supplement and can be compiled with pdfLaTeX.

The script `regenerate_tables.py` calls `reporting_analysis.py` to generate
`root_gap_audit.csv` and `reporting_analysis.json`. The root-gap plot in Figure 4
uses the common multiplier pool. Table S12 and Figure S5 use individual root
searches. Figure 3 and Table 4 compare M4 with M2 on all 18 configurations.
The supplementary flowchart is drawn in LaTeX. Figures S2–S5 and main-paper Figure 1 are drawn by
`make_supplement_figures.py`. Main-paper Figure 1 uses a two-asset example, independent
of the recorded solver runs.

Run `python3 scripts/check_root_diagnostics.py` to check that all six
covariance matrices have nonzero off-diagonal entries, reconstruct the
accepted root scaling for M2 and M4, check the 72 individual M1–M4 root
searches, and compare all five diagonals under both scoring protocols.
The multiplier check covers evaluated pairs at the root only.

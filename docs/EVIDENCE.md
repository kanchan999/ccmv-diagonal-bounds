# Evidence coverage and limitations

All scientific results in this release come from the coauthor's supplied
Windows campaign. Local Mac exploratory pilots, installation diagnostics,
and superseded bounded-weight commercial results are excluded.

- Four-mode campaign: 216 rows, 213 completed; M3 times out in all three
  repetitions for 100 stocks, k=10. A timeout node count is work processed,
  not a completed tree. Shared geometric means use 17 completed configurations.
- Tolerance campaign: 64 rows, 62 completed; tau is a multiplier-search
  stopping tolerance, not a certified dual or primal error bound.
- Root diagonal campaign: 90 rows. The SDP construction is approximate;
  no certified SDP optimality gap is supplied. Common multiplier pools have
  10-15 entries including repeated initial and terminal updated pairs.
- Original additional-target custom campaign: 64 rows, 60 completed.
- Single-thread M1/M4 campaign: 144 rows, all completed. Recorded objectives
  and integer nodes agree with original results; 48 medians can be recomputed.
- Commercial baseline at b=0.1: `commercial_baseline.json` is a transcription
  of the coauthor's supplied unrestricted-comparison report. Complete raw
  run folders are not available for every baseline observation. The original
  author Word report remains in the private research archive, not this release.
- Additional targets: 16 Gurobi summary rows and 16 CPLEX runs with supplied
  folders/logs. Each solver completes 12 and times out on 4. Logged CPLEX
  gap percentages are rounded; integer-optimal status supplies a zero gap
  where a raw parser field is absent. Incumbent agreement is not a timeout
  optimality certificate.
- All reconstructed Port 1--4 portfolios exceed target 0.1 (returns 0.165291--0.311271). This does not imply an inactive return multiplier at every node.
- The supplied supports have stock returns above 0.15; additional targets
  0.05, 0.10 and 0.15 are inactive at these solutions. The study has six
  underlying datasets and at most 100 assets.
- Scaling is accepted numerically, not through exact/interval arithmetic.
  Weight-selection cost and proximity to maximal enlargement were not
  separately recorded. Different multiplier searches can change branching.

The source comments describing earlier tests are not a claim that all
optional code paths were executed in this release. Post-processing checks
validate existing records and calculations; they are not new solver runs.

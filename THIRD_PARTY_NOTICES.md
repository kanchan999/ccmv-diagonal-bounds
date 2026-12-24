# Attribution and license

This research implementation builds on the branch-and-bound framework and
benchmark data released by Wei Xu, Jie Tang, Ka Fai Cedric Yiu, and Jian Wen
Peng in INFORMSJoC/2022.0344:

- Repository: https://github.com/INFORMSJoC/2022.0344
- Paper: https://doi.org/10.1287/ijoc.2022.0344
- Code archive: https://doi.org/10.1287/ijoc.2022.0344.cd
- Upstream commit checked: `479110fb659ef21239ed37f1e1560e071924fddb`

The upstream archive is distributed under the GNU General Public License
version 3. Its complete, unmodified license is reproduced at the root and
under `third_party/xu/`, alongside the upstream AUTHORS and README.
This release uses GPL-3.0 for the extension software as well. Attribution
does not imply endorsement by Xu et al. or INFORMS.

The extension by Anup, Yogesh Kumar, Namita Srivastava, and Kanchan Rajwar adds
the weighted diagonal, corrected enlargement gate, four-mode selection,
diagnostics, experiment drivers, indicator-model comparison infrastructure,
and table/figure regeneration. Several helpers inherit or adapt upstream
code. The released MATLAB executable statements match the supplied final
paper snapshot. Only comments, including attribution and distribution notices,
have changed.

Benchmark files were supplied with that snapshot and match the corresponding
upstream data files byte-for-byte. `docs/PROVENANCE.json` records their hashes
and source mapping. Stock workbooks contain the supplied S&P panel returns;
Port 1-4 contain the supplied mean and covariance arrays. No new data
collection or redistribution claim beyond the upstream archive is asserted.

MATLAB, CPLEX, and Gurobi are third-party products, not part of this license
grant. Install them separately under their own licenses. No credentials,
solver license files, or proprietary solver binaries are distributed here.

The entire upstream repository is not claimed as part of this extension.
Consult its original archive for the original paper's complete code and
results. Historical documentation in `third_party/xu/README.md` describes
that upstream project, not this paper's experimental results.

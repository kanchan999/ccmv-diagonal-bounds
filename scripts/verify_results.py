"""Verify preserved inputs and the single-thread rerun using Python stdlib."""
from pathlib import Path
from decimal import Decimal
import csv
import hashlib
import json
import statistics

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / 'results'

def rows(name):
    with (EVIDENCE / name).open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))

manifest = json.loads((ROOT / 'SHA256SUMS.json').read_text())
for name, expected in manifest.items():
    actual = hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
    assert actual == expected, f'Preserved input changed: {name}'

exp2 = rows('exp2_runs.csv')
exp3 = rows('exp3_runs.csv')
exp5 = rows('exp5a_runs.csv')
single = rows('custom_1thread_runs.csv')
summary = rows('custom_1thread_summary.csv')
for data, count, completed in [(exp2,216,213), (exp3,64,62),
                                (exp5,64,60), (single,144,144)]:
    assert len(data) == count
    assert sum(int(row['Completed']) for row in data) == completed

def key(row, target=None):
    return (row['Dataset'], int(row['k']), int(row['Mode']),
            Decimal(row['b'] if target is None else target))

original = {}
for data, target in [(exp2, '0.1'), (exp5, None)]:
    for row in data:
        if int(row['Mode']) in (1, 4) and 'stocks' in row['Dataset']:
            original.setdefault(key(row, target), []).append(row)

groups = {}
for row in single:
    assert row['Threads'] == '1' and row['Timeout'] == '0'
    old = original[key(row)]
    assert all(int(row['Nodes']) == int(r['Nodes']) for r in old)
    assert all(Decimal(row['Objective']) == Decimal(r['Objective']) for r in old)
    groups.setdefault(key(row), []).append(row)

assert len(groups) == len(summary) == 48
for row in summary:
    group = groups[key(row)]
    assert len(group) == 3
    assert statistics.median(Decimal(r['OptTime']) for r in group) == Decimal(row['MedianOptTime'])
    assert row['AllCompleted'] == '1' and row['AnyTimeout'] == '0'

report = {
    'preserved_input_hashes_verified': len(manifest),
    'single_thread_rows_verified_against_original_csv': len(single),
    'single_thread_medians_recomputed': len(summary),
    'single_thread_max_seconds': max(float(r['OptTime']) for r in single),
    'new_solver_runs_performed_by_this_verifier': 0,
    'scope': 'Recorded outputs and input integrity; not a certificate of all pruning decisions.'
}
print(json.dumps(report, indent=2))

# Verification record

The direct blocking-pair test found 268 stable matchings among the 40,320 assignments in the XOR market.

## Local windows

The main local programs add one legal cycle at a time. The second program constructs layers of simultaneous cycles and uses conjugacy of worker labels. Each cycle after the first layer must meet the preceding layer. This is the decomposition into levels given by one plus the maximum predecessor level. The layer program reconstructs ideals from maximal antichains. The complete joint-signature sets agreed row for row.

| Local workers | Allowed cycle excess | Event counts covered | Layer histories after symmetry | Distinct joint signatures |
| ---: | --- | --- | ---: | ---: |
| 5 | All | 0 through 10 | 34,304 | 1,893 |
| 6 | At most 6 | 0 through 15 | 259,681,708 | 146,546 |

Cycle excess is the sum of the lengths of the cycles minus twice their number. For the two local signature tables, SHA-256 of the uncompressed text with numeric tuple order, one ASCII space between fields, and one LF per row is

```text
b9510de365abfbf3f0e5c99f0717f590d5a37f9687244377acf25c97b1f03409  five.txt
d93e50ced93c39fade7f9879519d5f8e4d5caecd728a2ba63db2d3d7aa2f913c  six.txt
```

With at most seventeen four-event antichains, the replay gives **268** through 24 rotations. For 25 to 28 rotations it gives **54452/207**, whose integer part is 263. The checker uses the six-worker excess-six table only in the latter case.

## Nine-step frontiers

The primary program counts incomparable tuples. The audit reconstructs predecessor and successor cones directly from pairwise worker overlaps, and counts ideals by branching on membership of a pivot event. It uses a different label symmetry and retains commuting orders of transition groups. The two programs share the representation of pending swaps and the generation of prefixes and suffixes. Enumeration paths can repeat a word.

| Workers changed first | Main paths | Audit paths | Main maximum | Audit maximum |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 24,676,032 | 52,592,420 | 268 | 268 |
| 6 | 423,456 | 118,600 | 250 | 250 |
| 8 | 3,834,048 | 1,025,412 | 268 | 268 |

## Interval schedules

The schedule checker tests the injection in the manuscript against the interval condition in the Left to Solve subgoal. It exhausts the schedules with three and four workers up to initial relabeling and deletion of repeated consecutive matchings. All 14 schedules on three workers passed. All 2,366 on four workers passed, including 507 with simultaneous disjoint cycles. In the four-worker run, 13,253 schedule-assignment pairs met the condition and were recovered by executing the selected ideal.

## Replaying the audit programs

From the repository root, with a C++17 compiler and Python 3.10 or later, the following commands produce the audit tables, compare them to the released rows and replay the nine-step audit. Use a temporary working directory for compiled files and outputs.

```sh
work=$(mktemp -d)
c++ -O3 -std=c++17 checkers/local_audit.cpp -o "$work/local-audit"
c++ -O3 -std=c++17 checkers/frontier_audit.cpp -o "$work/frontier-audit"
nice -n 19 "$work/local-audit" 5 > "$work/five.txt"
nice -n 19 "$work/local-audit" 6 6 > "$work/six.txt"
gzip -cd spectra/five.txt.gz | cmp - "$work/five.txt"
gzip -cd spectra/six.txt.gz | cmp - "$work/six.txt"
python3 checkers/certificate.py "$work/five.txt" "$work/six.txt"
nice -n 19 "$work/frontier-audit"
python3 checkers/schedule_audit.py
```

The theorem rests on the written reductions and finite computations. These checks do not constitute an end-to-end Lean proof or peer review.

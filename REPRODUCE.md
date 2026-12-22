# Reproducing the results

**Worst-case and average-case bounds for shortest separating subsequences**

Duo Huang, Anhui University

Run commands from the repository root with assertions enabled in CPython 3.10 or later. Python checks use the standard library. Two simulation programs use C++17. The full profile experiment for Figure 1 is the most time-consuming step.

## Combined search and packed transitions

```sh
python code/separator.py 000 001
python code/check_search.py
python code/check_rows.py
python code/check_tiles.py
```

The function `search(source, target, alphabet="01", width=4)` in [separator.py](code/separator.py) returns the branch and the result. Use ordinary words and a positive power of two for the width. The model reserves a period for padding. Source positions start at one. The result is `None` on containment.

The branch rule of Section 7 limits layer visits to the smaller of the interval area and the square budget. For each of 65,025 binary and 14,641 ternary pairs, `check_search.py` checks the optimal length, source positions, witness and branch using explicit subsequence sets, direct embedding tests and widths 1, 2, 4 and 8. A run gives the following totals.

| Alphabet | Contained | Layers | Intervals | Squares |
| --- | ---: | ---: | ---: | ---: |
| Binary | 25,220 | 100,498 | 10,502 | 123,880 |
| Ternary | 4,444 | 11,235 | 2,892 | 39,993 |

The other two scripts check the packed solvers separately on exhaustive and stress inputs, including unbalanced sizes. See [rows.py](code/rows.py), [tiles.py](code/tiles.py) and [packed_trace.py](code/packed_trace.py). The programs implement the encodings, tie tests, dynamic program and reconstruction with explicit edge sequences and memoization. The paper analyzes precomputed tables and a tree representation of large edges. Python timings do not measure that bound.

## Bridge law and finite hit probabilities

```sh
python code/renewal_check.py data/variance-output.txt
python code/finite_check.py
python code/hit_counts.py 1024
```

- Section 9.4 gives the joint generating function of the bridge. The first script compares two moments from its expansion with the lag recurrence, direct language enumeration and the archived prefix-set computation.
- Section 9.5 derives the finite-target generating function. The second script compares 100 coefficients with all 1,046,529 ordered pairs of lengths zero through nine.
- Section 9.6 rationalizes the denominator to obtain a fixed recurrence. The last script computes exact counts and prints [the errors in Table 2](data/accuracy.csv). The two corrected columns use the half-step CDF and unshifted point-probability formulas in Proposition 14. These values come from the complete grid of source lengths from zero through each target length.

## Layer and interval searches without a cap

Section 2 gives the layer and interval searches. Section 7 proves the
per-input bound of Theorem 1. Section 8 gives the average-case analysis. Appendix A treats targets
with unequal hit probabilities or multiple letters per position.

The functions in `code/intervals.py` return a shortest separator with
one-based positions or `None` for containment. Start Python in the
`code` directory. Give an ordinary source and either a target word or a
sequence of nonempty strings listing the allowed symbols at each
position. A target position can supply only one letter.

```python
from intervals import adaptive_witness, interval_witness, intervals

print(adaptive_witness("010", ("0", "01", "1")))  # ('10', [2, 3])
print(interval_witness("000", "001"))             # ('000', [1, 2, 3])
print(adaptive_witness("01", "001"))              # None
print(intervals("000", "001")[1])                 # 3
```

Use the third argument for a different alphabet. The last line reports
the area in Theorem 3. The row intervals in the implementation are
half-open, including an empty final row. The optional pass budget in
`witness.py` applies only to the initial layer search. When exhausted
the scan returns `BUDGET_REACHED` and the adaptive algorithm switches
to the interval algorithm. The value `None` is reserved for containment.

From the repository root run `python code/check_intervals.py`.
It compares all three routines with explicit subsequence sets, verifies
positions and checks the budget decision. The following sizes include
empty strings.

| Alphabet and target | Maximum lengths | Ordered pairs |
| --- | ---: | ---: |
| Unary | 10 | 121 |
| Binary | 7 | 65,025 |
| Ternary | 4 | 14,641 |
| Binary with allowed sets 0, 1 and 01 | 5 | 22,932 |

For each ordinary source and target length the script compares the
exact average of the areas with the binomial formula in Theorem 8.
The set-valued check assigns masses 1/6, 1/3 and 1/2 to the three
target sets. It computes the area two ways, summing over all targets
and convolving the two independent waiting-time distributions at each
cut. Both checks use rational arithmetic. The last tests use the two
extreme families and 180 longer ternary pairs with set-valued targets.

Run `python code/check_recovery.py` with assertions enabled in CPython.
It solves the full table without pruning, follows each returned path
through the table, and checks its cost at every source prefix. It also
records the endpoints and midpoint of each recursive split, and checks
the sum of the rectangle heights times their state differences. This
last sum counts the iterations over target states in midpoint calls.

For the 65,025 ordered binary pairs through length seven, the script
also checks the exact distribution of each column count in Theorem 8.
Each comparison fixes a source word, target length and column and
enumerates every binary target of that length. There are 9,180 such
comparisons. The case of an empty target is included as a boundary
check. A further 216 cases cover longer strings, extreme length
ratios and set-valued targets.

## Table 1 (uncapped baseline)

Run `python code/search_counts.py` from the repository root.
The script regenerates and checks all 1,152 rows of
`data/search-counts.csv` before printing the final confirmation.
For each N in 1024, 4096, 16384, use source lengths floor(rN) in the
order r = 0.500, 0.535, 0.57044. Starting once with Python
`Random(20261213)`, each replicate takes m bits and then N bits
using `getrandbits`, writing the most significant bit first and
padding with zeros on the left. The three methods use each pair.
A replicate index runs from 0 to 127 within each group.

The columns after the replicate index count initial nonterminal state
visits. The layer count uses the exact minimum length from
`code/slack.py` and the binary target's full-alphabet absent length
computed by counting complete arches. The interval count uses both
greedy scans. The adaptive count includes passes discarded on a
switch. Containment gives three zeros. The program prints the three
means and the paired mean of adaptive minus layers, each with sample
standard deviation divided by the square root of 128 in parentheses.
Divide by 1,000 for Table 1. A displayed zero in the last column means
all 128 paired differences were zero. The counts omit preprocessing
and witness reconstruction.

## Layer search

Run `python code/witness.py` with Python 3.10 or later. The implementation of Theorem 2 uses the source successor table in `code/slack.py` and a target table allowing multiple letters per position. It compares the shortest witness and its one-based source positions with explicit subsequence sets on 65,025 ordered binary pairs (lengths 0 through 7) and 14,641 ordered ternary pairs (lengths 0 through 4). The final checks use both families from the introduction at five sizes.

To run a single query, start Python in the `code` directory and import the function.

```python
from witness import shortest_witness

print(shortest_witness("011", "001"))  # ('11', [2, 3])
print(shortest_witness("000", "001"))  # ('000', [1, 2, 3])
print(shortest_witness("01", "001"))   # None (containment)
```

Use the third argument to specify a different fixed alphabet. The search computes the shortest length before reconstructing the witness. The reconstruction splits on a unit-cost step and releases the two working rows before recursing.

The witness routine takes the entire alphabet as an argument. The
complexity analysis assumes valid input encoded as alphabet indices.
The Python routine also checks membership against the supplied string
of symbols. For a variable alphabet this validation can take time
proportional to the alphabet size per input character. The length-only
helper in `code/slack.py` restricts the alphabet to letters present in
the source. It gives the same answer length, but the reference absent
length and the number of search layers can change. Use `shortest_witness`
with the specified full alphabet for Theorem 2.

## Running time and scan counts

Run `python code/check_scan_cost.py` in a standard CPython session
with assertions enabled. The script observes `shortest_witness` in
`code/witness.py` using the Python line tracer. Run it outside a
debugger or coverage session. It counts target states just before
the test for reachability. It measures work in visits, independent of
processor speed. It also traces the interval and adaptive routines on
320 set-valued targets, checking the counts against separate prefix and
suffix tests at every cut and the length against a full suffix-pair DP.

For each pair of binary words of lengths zero through seven, the script
computes the two subsequence sets and finds the shortest missing length
of the target. Containment gives no scan. For every other input the
initial search visits exactly (N+1)(1+e) nonterminal states. The script
also checks the reconstruction visits against the sum of the row
widths over recursion depths. At depth j the widths in nonterminal
states sum to at most N+1, and each call uses at most
1+floor(e/2^j) layers. There are at most 1+ceil(log2(1+e)) depths,
giving at most three times the initial visit count. This check includes
the empty target as an implementation test. The expected-time theorem
uses N at least one.

For fixed m,N the number of pairs that reach the search equals
2^m times the sum of binomial coefficients binom(N,j) over 0 <= j < m.
The check counts all 64 choices of the two lengths separately. The
expected output is

```text
65025 pairs, 58720 noncontainments, 477348 initial state visits
Interval and adaptive trace counts agree on 320 set-valued targets.
```

## Independent rational enclosure of the threshold

```sh
python code/bridge_certificate.py 14
```

The script needs only Python 3 and its standard library. It enumerates every short-arch label list through length 14. Each expected hitting time is computed as a rational by solving the two-outcome first-step equation on the reachable states. A conditional bound accounts for all longer bridges. The final rows give

```text
F_14  = 2536305336605/137438953472
S_14  = 15411077480494821/4503599627370496
lower = 7707081770822657/13510798882111488
upper = 2569050163433131/4503599627370496
width = 1/196608
```

The full run, including all 15 intermediate rows, is in `data/threshold-output.txt`. Both rational endpoints round to 0.57044. No simulation enters this certificate. A smaller cutoff prints a wider certified interval.

## Gaussian-window variance

```sh
python code/variance_certificate.py 14
```

This computes a rational interval for the variance in the Gaussian
hit-probability limit of Theorem 10. The cutoff counts short arches in
one bridge. For each label list the program computes the mean and
second moment of the waiting time on the reachable states. The length
of the long arch is independent of this waiting time given the number
of short arches, which supplies the mixed moment with the target
length. For bridges beyond the cutoff, matching a single legal word
bounds the second moment by that of a sum of geometric waiting times.

At cutoff 14 the resulting interval lies inside [0.6221, 0.6305].
The complete rational endpoints, truncated sums and bound on the omitted
contribution are in `data/variance-output.txt`.

## Deterministic shape bounds

Run `python code/defect_certificate.py` for the five lower bounds in Appendix C and `python code/upper_shape.py --check` for the two constructive upper endpoints and the exact bound `2781/8000` at ratio 0.535. The guaranteed limiting excess per million target bits is at least 215, 141, 62, 44 and 3 at ratios 0.510, 0.520, 0.535, 0.540 and 0.560, respectively.

For the finite-block example in Section 10.2, run the following from the repository root. The first number is the exact mean and the second is the number of distinct residual sets cached across all 256 source words, including the absorbing state.

```sh
cd code
python -c "from fractions import Fraction; from finite_shape import block_stats, hitting_stats; print(block_stats(8,4,Fraction(5,4))[0], hitting_stats.cache_info().currsize)"
```

The output is `23049/2048 571`. Return to the repository root for the commands below.

## Finite checks

Run from the repository root with Python 3.10 or later.

```sh
python code/phase_check.py
python code/slack.py
python code/check.py
python code/check_layers.py
```

The first script compares the earliest hit with direct enumeration on 16,129 binary word pairs. The second checks the excess-layer algorithm on 16,129 binary and 14,641 ternary pairs. The third checks finite-block profiles and local defect extraction; it imports `code/finite_shape.py`. The fourth compares the ordered omission-budget states with explicit enumeration.

## Finite-word illustration

Figure 1 uses the 16 means for target length 1,048,576 and the grid 0.505, 0.510, …, 0.580. The full recorded table is `data/curve-values.csv`; the column `mean_excess_over_N` is multiplied by 1,000 for plotting. The 256 individual distances are in `data/figure1-instances.csv`. Each row gives the group (1–4 in the seed order below), zero-based replicate, target length, ratio, source prefix length, target's shortest absent length h, directed distance d, and excess d−h. All 16 pairs have finite distances throughout this grid. The bars show one pointwise Monte Carlo standard error. The same pairs contribute to each ratio. The five open triangles denote the certified lower bounds from Appendix C and the vertical line comes from the threshold certificate.

To regenerate the underlying profiles, compile the C++17 program (a large computation). Commands below use a POSIX shell and can be issued individually on Windows with the corresponding executable name and output redirection.

```sh
c++ -O3 -std=c++17 code/curve_experiment.cpp -o profile
./profile 1048576 4 429235 > group-429235.csv
./profile 1048576 4 398521 > group-398521.csv
./profile 1048576 4 443823 > group-443823.csv
./profile 1048576 4 873421 > group-873421.csv
python code/figure_means.py --instances figure1-replay.csv group-429235.csv group-398521.csv group-443823.csv group-873421.csv
```

Each repeated experiment generates one target and one source. For each ratio, `figure_means.py` finds the first excess whose minimum source length fits the chosen prefix, then averages over the 16 pairs.

The repository also retains the full grid of 161 ratios at each of three target lengths. At the smallest ratios some distances are infinite. The mean and standard error use the finite pairs, whose count is reported separately. To reproduce all 483 rows, run the two additional seed groups below and combine all six groups.

```sh
./profile 65536 96 913517 > group-913517.csv
./profile 262144 20 743583 > group-743583.csv
python code/figure_means.py --full-grid curve-replay.csv group-913517.csv group-743583.csv group-429235.csv group-398521.csv group-443823.csv group-873421.csv
```

## Gaussian-window simulation (Figure 3)

From the repository root, regenerate the counts, standardized coordinates, residuals and pointwise Wilson intervals used in Figure 3:

```sh
python code/window_hits.py --output window-replay.csv
```

The two target lengths have separate fixed seeds. Each length uses the same 4,096 pairs at its nine source lengths. The reference curve uses the certified threshold midpoint and a reference standard deviation of 0.7914.

## Simultaneous confidence bounds for the shape

The recorded binary corpus contains 8,192 draws under the independent fair-bit sampling model. The C++17 program computes the truncated block profiles. A separate exploratory sample was used to choose five budgets per ratio before the 8,192,000 confirmation bytes were drawn. The 25 budgets are listed in the driver's `TESTS` mapping. All 25 products use only the recorded confirmation corpus. The repository includes that corpus and the fixed design; the exploratory observations are not included. The reported limits have simultaneous 99.9% coverage under that sampling model. Appendix C also gives deterministic upper bounds.

```sh
c++ -O3 -std=c++17 code/sample_blocks.cpp -o code/sample_blocks
python code/check_certificates.py
python code/certify_grid.py
```

On Windows name the executable `code/sample_blocks.exe`. Use the supplied `data/grid-fair-bits.bin` to reproduce the published values. In increasing order of source ratio the smallest tested budgets at which the null was rejected are 1338, 1300, 1256, 1244 and 1194.

## Plotting conventions

The computational checks use integer and rational arithmetic for the
certificates. The measured distances in Figure 1 and hit counts in
Figure 3 come from the C++ and Python programs above. In Figure 3(b)
the plotted coordinates of the dots and squares have horizontal offsets
of -0.06 and +0.06 respectively. The CSV stores the unshifted coordinates.
Each residual and its interval use the unshifted normal reference value.

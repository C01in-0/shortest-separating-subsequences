# Worst-case and average-case bounds for shortest separating subsequences

**Duo Huang** · Anhui University · 23 December 2026

[Preprint (PDF)](paper.pdf) · [Proofs and LaTeX](paper/manuscript.tex) · [Reproduction guide](REPRODUCE.md) · [Citation](CITATION.cff)

Given two strings, find a shortest subsequence of the first that cannot be embedded in the second. Return its positions in the first string. If the entire first string embeds in the second, report containment.

For example, both `011` and `000` fail to embed in `001`. Two letters suffice to explain the first failure, since `11` is absent. In the second example every proper subsequence still fits, so all three zeros are necessary.

## Results

For a fixed alphabet, write $m$ and $N$ for the source and target lengths and $n=m+N+2$.

- **Worst case.** We recover a shortest witness in $O(n+mN/\log^2 n)$ time and $O(n)$ words on a word RAM. When one boundary of a square needs too many bits, the algorithm subdivides the square. The total variation of the dynamic program bounds the number of subdivisions.
- **Random binary words.** For two independent fair binary strings, Theorem 1 gives the expected cost of the combined search up to constant factors for all lengths. The threshold for the source to contain a shortest absent word of the target is $\rho=(4-1/\sqrt{3})/6$, approximately 0.57044162. A witness chosen from the target alone typically needs a source of length about $2N/3$.
- **Finite lengths.** The joint generating function yields an exact recurrence for the number of pairs that hit this threshold event. A correction to the Gaussian approximation reduces its uniform error to $O(N^{-1})$. At $N=1024$ the maximum absolute error over the 1,025 source lengths from zero through 1,024 falls from 0.006919 to 0.000282.

| Source length | Expected running time of the combined search |
| --- | --- |
| $m=N/2+O(\sqrt{N})$ | $\Theta(N^{3/2})$ |
| $m=\lfloor\alpha N\rfloor$, fixed $1/2<\alpha<\rho$ | $\Theta(N^2/\log^2 N)$ |
| $m=\rho N+O(\sqrt{N})$ | $\Theta(N)$ |

## Run an example

From the repository root with Python 3.10 or later, run

```sh
python code/separator.py 011 001
python code/finite_check.py
python code/hit_counts.py 1024
```

The first command prints `tiles ('11', [2, 3])`. The positions are one-based. The Python solver uses memoized lookups to expose the transitions. The complexity proof uses precomputed tables on a word RAM. The last command reproduces [the finite-length errors](data/accuracy.csv) from integer counts.

## Files

| Path | Contents |
| --- | --- |
| [paper/](paper/) | Main text, appendices, figure sources and proofs |
| [code/](code/) | Search routines, exact counting, independent checks and simulation programs |
| [data/](data/) | Integer certificates, sampling records, fixed random bits and figure data |

To compile the preprint, change to `paper/` and run `pdflatex -no-shell-escape manuscript.tex` three times. Keep `data/` next to `paper/`. The source uses Latin Modern, microtype, amsmath, amsthm, hyperref and pgfplots.

## Citation

Huang, Duo (2026). *Worst-case and average-case bounds for shortest separating subsequences*. Preprint, [version 1.0](https://github.com/C01in-0/shortest-separating-subsequences/tree/v1.0).

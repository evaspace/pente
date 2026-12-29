# pente

Variation tables (tableaux de variations) of sequences and functions, as a LaTeX `array` that KaTeX and MathJax render.
The signs and the arrows come from sympy, so the table cannot contradict the computation.

<img src="docs/sample.png" width="640" alt="Two variation tables rendered by KaTeX: u_n = n squared minus 4n decreases from 0 to minus 4 at n = 2 then increases to plus infinity; f(x) = x e to the minus x on 0 to plus infinity increases to e to the minus 1 at x = 1, where f prime is 0, then decreases to 0">

```bash
$ pente "n**2-4*n" --sequence
\begin{array}{c|ccccc} n & 0 &  & 2 &  & +\infty \\ \hline u_{n+1}-u_n &  & - &  & + &  \\ \hline u_n & 0 & \searrow & -4 & \nearrow & +\infty \end{array}
```

Written for [EPITA Doomscrolling](https://epitadoomscrolling.pierref.eu), an exam training site for EPITA prépa
students, where every « sens de variation » answer must end with its table to get full marks.
By [Morgan Pierrefeu](https://morgan.pierref.eu).

## Install

```bash
pip install git+https://github.com/evaspace/pente
```

Without installing anything, with [uv](https://docs.astral.sh/uv/):

```bash
uvx --from git+https://github.com/evaspace/pente pente "x**3-3*x"
```

## Use

Sequence: sign of $u_{n+1}-u_n$ on the integers from `--start`.

```bash
pente "n/(n+1)" --sequence                    # increasing, limit 1
pente "2**n/factorial(n)" --sequence --start 1  # constant from 1 to 2, then decreasing
pente "Sum(1/k**2, (k, 1, n))" --sequence --start 1
```

Function: sign of $f'$ between its zeros on `]--from, --to[`, values or one-sided limits at the ends, `0` under each zero of $f'$.

```bash
pente "x**3-3*x"
pente "log(x)/x" --from 0
pente "x*exp(-x)" --from 0 --to oo --dollars   # wrapped in $$ ... $$
```

Expressions use sympy syntax (`**`, `exp`, `log`, `sqrt`, `factorial`, `Sum`). Options: `--name` for the last row
label, `--no-limit` to leave the $+\infty$ cell empty. The French options (`--suite`, `--debut`, `--de`, `--a`,
`--nom`, `--sans-limite`) still work.

From Python:

```python
import pente
pente.sequence("n**2-4*n")       # LaTeX string
pente.function("x*exp(-x)", 0)   # left end 0, right end +oo
```

## How it decides

- Sequences: the difference $u(n+1)-u(n)$ is simplified, its sign is computed exactly (no float: $2^{37}/37!$ is not 0)
  up to past its last real zero, then checked further; neighbouring intervals of the same sign are merged.
- Functions: zeros of $f'$ on the open interval with `solveset`, sign at one point of each interval, same merge
  (a zero of $f'$ without sign change, like $x^3$ at 0, is not a column).
- A limit sympy cannot compute (the harmonic sum $\sum_{k=n}^{2n-1}\frac1k$) is left as an empty cell, never guessed.

## Tests

```bash
python -m unittest tests.test_pente
```

## License

MIT

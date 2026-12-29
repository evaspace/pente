"""pente: variation tables (tableaux de variations) for sequences and functions, as LaTeX `array`.

The sign row and the arrows come from sympy, not from the author: the table cannot contradict the calculus.
Sequences: sign of u(n+1) - u(n) on the integers. Functions: sign of f'(x) between its zeros on an interval.
Output renders in KaTeX and MathJax (no tkz-tab needed).

    $ pente "n**2 - 4*n" --sequence --start 0
    $ pente "x*exp(-x)" --from 0 --to oo
"""
import argparse
import sys

import sympy as sp

__version__ = "0.2.0"

n, x = sp.symbols("n x", real=True)
ARROW = {1: r"\nearrow", -1: r"\searrow", 0: r"\longrightarrow"}
SIGN = {1: "+", -1: "-", 0: "0"}


def tex(v):
    """LaTeX of a value; +oo / -oo as \\pm\\infty."""
    return {sp.oo: r"+\infty", -sp.oo: r"-\infty"}.get(v, sp.latex(v))


def _parse(expr, var):
    e = sp.sympify(expr, locals={var.name: var, "e": sp.E})
    return e.subs(sp.Symbol(var.name), var)


def _sign(v):
    """Exact sign of a number (no float rounding: 2**37/37! is tiny, not 0)."""
    v = sp.simplify(sp.sympify(v).doit())
    if v.is_zero:
        return 0
    if v.is_positive is None:  # sympy cannot decide: high-precision numeric value
        return 1 if sp.N(v, 50) > 0 else -1
    return 1 if v.is_positive else -1


def _limit(e, var, at, dir="+"):
    """Limit, or None when sympy cannot compute it (the cell is left empty)."""
    try:
        r = sp.limit(e, var, at, dir)
    except (NotImplementedError, ValueError):
        return None
    return None if isinstance(r, sp.Limit) or r.has(sp.AccumBounds) else r


def _array(var_tex, deriv_tex, name_tex, points, signs, values, zeros=()):
    """points: k column labels, signs: k-1 interval signs (+1, -1, 0), values: k value cells ('' = empty),
    zeros: indices of the points where the derivative vanishes (a 0 is written under them)."""
    top, mid, bot = [], [], []
    for i, p in enumerate(points):
        top.append(p)
        mid.append("0" if i in zeros else "")
        bot.append(values[i])
        if i < len(signs):
            top.append("")
            mid.append(SIGN[signs[i]])
            bot.append(ARROW[signs[i]])
    cols = "c|" + "c" * len(top)
    rows = [" & ".join([var_tex] + top), " & ".join([deriv_tex] + mid), " & ".join([name_tex] + bot)]
    return r"\begin{array}{%s} %s \\ \hline %s \\ \hline %s \end{array}" % (cols, rows[0], rows[1], rows[2])


def _runs(points, signs, values):
    """Merge neighbouring intervals of the same sign: the table keeps only the points where the sign changes."""
    keep = [0] + [i for i in range(1, len(signs)) if signs[i] != signs[i - 1]] + [len(points) - 1]
    merged = [signs[i] for i in keep[:-1]]
    return [points[i] for i in keep], merged, [values[i] for i in keep]


def suite(expr, debut=0, horizon=60, limite=True, nom="u_n"):
    """Variation table of the sequence u_n = expr (in n) for n >= debut, from the sign of u(n+1) - u(n).

    The sign is computed on debut..K, K past the last real zero of the difference (sympy) or `horizon`;
    after K it must be the sign of the difference at infinity, else ValueError."""
    u = _parse(expr, n)
    d = sp.simplify((u.subs(n, n + 1) - u).doit())
    zeros = []
    num = sp.numer(sp.together(d))
    if num.is_polynomial(n):
        zeros = [float(r) for r in sp.Poly(num, n).real_roots()] if sp.Poly(num, n).degree() > 0 else []
    k = max([debut + 3] + [int(z) + 3 for z in zeros])
    # past the last zero the sign is constant (polynomial numerator); otherwise check it up to the horizon
    check = range(k, debut + horizon) if not num.is_polynomial(n) else range(k, k + 3)
    signs = [_sign(d.subs(n, i)) for i in range(debut, k)]
    if any(_sign(d.subs(n, i)) != signs[-1] for i in check):
        raise ValueError(f"sign of u(n+1)-u(n) not settled at n={k - 1}: raise horizon")
    points = [str(i) for i in range(debut, k)] + [r"+\infty"]
    values = [tex(sp.simplify(u.subs(n, i).doit())) for i in range(debut, k)]
    lim = _limit(u, n, sp.oo) if limite else None
    values.append(tex(lim) if lim is not None else "")
    signs = signs + [signs[-1]]
    return _array("n", r"u_{n+1}-u_n", nom, *_runs(points, signs, values))


def fonction(expr, de=-sp.oo, a=sp.oo, nom="f(x)"):
    """Variation table of f(x) = expr on ]de, a[ (ends included when finite), from the sign of f' between its zeros."""
    f = _parse(expr, x)
    de, a = sp.sympify(de), sp.sympify(a)
    fp = sp.simplify(sp.diff(f, x))
    zs = sp.solveset(sp.Eq(fp, 0), x, sp.Interval.open(de, a))
    if not isinstance(zs, sp.FiniteSet) and zs is not sp.S.EmptySet:
        raise ValueError(f"zeros of f' = {fp} on ]{de}, {a}[ are not a finite set: {zs}")
    pts = [de] + sorted(zs, key=float) + [a]
    signs = []
    for lo, hi in zip(pts, pts[1:]):
        mid = (lo + hi) / 2 if lo.is_finite and hi.is_finite else (hi - 1 if lo == -sp.oo else lo + 1)
        if lo == -sp.oo and hi == sp.oo:
            mid = sp.Integer(0)
        signs.append(_sign(fp.subs(x, mid)))
    def val(p):
        if p.is_finite:
            v = f.subs(x, p)
            if v.is_finite:
                return tex(sp.simplify(v))
        lim = _limit(f, x, p, "+" if p == de else "-")
        return tex(lim) if lim is not None else ""
    values = [val(p) for p in pts]
    deriv = "f'(x)" if nom == "f(x)" else nom.replace("(x)", "'(x)")
    pts_tex = [tex(p) for p in pts]
    # merge intervals of the same sign (f' vanishing without changing sign, like x^3 at 0)
    keep = [0] + [i for i in range(1, len(signs)) if signs[i] != signs[i - 1]] + [len(pts) - 1]
    return _array("x", deriv, nom, [pts_tex[i] for i in keep], [signs[i] for i in keep[:-1]],
                  [values[i] for i in keep], zeros=set(range(1, len(keep) - 1)))


def sequence(expr, start=0, horizon=60, limit=True, name="u_n"):
    """English name of `suite`."""
    return suite(expr, start, horizon, limit, name)


def function(expr, start=-sp.oo, end=sp.oo, name="f(x)"):
    """English name of `fonction`."""
    return fonction(expr, start, end, name)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="pente", description="Variation table (LaTeX array) of a sequence or a function.")
    ap.add_argument("expr", help="u_n in n (with --sequence) or f(x) in x, sympy syntax: n**2-4*n, x*exp(-x), log(x)")
    ap.add_argument("--sequence", "--suite", dest="suite", action="store_true", help="sequence mode: sign of u(n+1)-u(n)")
    ap.add_argument("--start", "--debut", dest="debut", type=int, default=0, help="first index of the sequence (default 0)")
    ap.add_argument("--no-limit", "--sans-limite", dest="sans_limite", action="store_true", help="sequence: leave the +oo value cell empty")
    ap.add_argument("--from", "--de", dest="de", default="-oo", help="function: left end (default -oo)")
    ap.add_argument("--to", "--a", dest="a", default="oo", help="function: right end (default oo)")
    ap.add_argument("--name", "--nom", dest="nom", help="name in the last row (default u_n or f(x))")
    ap.add_argument("--dollars", action="store_true", help="wrap in $$ ... $$")
    args = ap.parse_args(argv)
    try:
        if args.suite:
            out = suite(args.expr, args.debut, limite=not args.sans_limite, nom=args.nom or "u_n")
        else:
            out = fonction(args.expr, args.de, args.a, nom=args.nom or "f(x)")
    except (ValueError, sp.SympifyError, TypeError) as err:
        print(f"pente: {err}", file=sys.stderr)
        return 1
    print(f"$${out}$$" if args.dollars else out)
    return 0


if __name__ == "__main__":
    sys.exit(main())

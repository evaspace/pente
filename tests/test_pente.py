import subprocess
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import pente  # noqa: E402


def cells(table):
    """Rows of a LaTeX array as lists of stripped cells."""
    body = table.split("}", 2)[2].rsplit(r"\end{array}", 1)[0]
    return [[c.strip() for c in row.split("&")] for row in body.split(r"\\ \hline")]


class Monotonic(unittest.TestCase):
    def test_derivative_without_zero(self):
        self.assertEqual(cells(pente.fonction("log(x)", 0)),
                         [["x", "0", "", r"+\infty"], ["f'(x)", "", "+", ""], ["f(x)", r"-\infty", r"\nearrow", r"+\infty"]])
        self.assertIn(r"\searrow", pente.fonction("exp(-x)"))


class English(unittest.TestCase):
    def test_same_tables(self):
        self.assertEqual(pente.sequence("n/(n+1)", start=1, name="v_n"), pente.suite("n/(n+1)", debut=1, nom="v_n"))
        self.assertEqual(pente.function("x*exp(-x)", 0), pente.fonction("x*exp(-x)", 0))

    def test_same_options(self):
        def out(*args):
            return subprocess.run([sys.executable, pente.__file__, *args], capture_output=True, text=True, check=True).stdout
        self.assertEqual(out("n**2", "--sequence", "--start", "1", "--no-limit", "--name", "v_n"),
                         out("n**2", "--suite", "--debut", "1", "--sans-limite", "--nom", "v_n"))
        self.assertEqual(out("log(x)", "--from", "0", "--to", "9"), out("log(x)", "--de", "0", "--a", "9"))


class Suite(unittest.TestCase):
    def test_sign_change(self):
        n, d, u = cells(pente.suite("n**2-4*n"))
        self.assertEqual(n, ["n", "0", "", "2", "", r"+\infty"])
        self.assertEqual(d, [r"u_{n+1}-u_n", "", "-", "", "+", ""])
        self.assertEqual(u, ["u_n", "0", r"\searrow", "-4", r"\nearrow", r"+\infty"])

    def test_tiny_difference_is_not_zero(self):
        _, d, u = cells(pente.suite("2**n/factorial(n)", debut=1))
        self.assertEqual(d[1:], ["", "0", "", "-", ""])  # u_1 = u_2, then strictly decreasing
        self.assertEqual(u[-1], "0")

    def test_unknown_limit_left_empty(self):
        self.assertEqual(cells(pente.suite("Sum(1/k,(k,n,2*n-1))", debut=1))[2][-1], "")


class Fonction(unittest.TestCase):
    def test_zero_of_derivative(self):
        x, d, f = cells(pente.fonction("x*exp(-x)", 0))
        self.assertEqual(x, ["x", "0", "", "1", "", r"+\infty"])
        self.assertEqual(d, ["f'(x)", "", "+", "0", "-", ""])
        self.assertEqual(f, ["f(x)", "0", r"\nearrow", "e^{-1}", r"\searrow", "0"])

    def test_cubic(self):
        x, _, f = cells(pente.fonction("x**3-3*x"))
        self.assertEqual(x, ["x", r"-\infty", "", "-1", "", "1", "", r"+\infty"])
        self.assertEqual(f[1::2], [r"-\infty", "2", "-2", r"+\infty"])

    def test_cli(self):
        out = subprocess.run([sys.executable, "pente.py", "n/(n+1)", "--suite", "--dollars"], capture_output=True,
                             text=True, cwd=Path(__file__).resolve().parent.parent)
        self.assertTrue(out.stdout.startswith("$$\\begin{array}"))


if __name__ == "__main__":
    unittest.main()

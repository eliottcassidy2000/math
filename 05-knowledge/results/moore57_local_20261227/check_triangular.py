"""Exact integer screens and a C++ quadratic-residue sieve for triangular factorials."""
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
import subprocess
import tempfile


def prime(t):
    return t >= 2 and all(t % j for j in range(2, isqrt(t) + 1))


def log_interval(n, digits=24):
    # ln(n) = 2*atanh((n-1)/(n+1))
    z = F(n-1, n+1)
    a = 2*sum(z**j/j for j in range(1, 2*digits, 2))
    b = a + 2*z**(2*digits+1)/((2*digits+1)*(1-z*z))
    return a, b


P = 1
bounds = [0, 0]
solutions = []
for n in range(769):
    if prime(n):
        P *= n
    A = 2*factorial(n)
    if A**2 < P**7:
        bounds[0] = n
    if A < P**4:
        bounds[1] = n
    v = isqrt(4*A+1)
    if v*v == 4*A+1:
        solutions.append((n, (v-1)//2, A//2))
assert bounds[:2] == [48, 113]
assert solutions == [(0, 1, 1), (1, 1, 1), (3, 3, 6), (5, 15, 120)]
print("Baker 7/4 and exponent 2 last radical candidates through 768", bounds[:2])
print("Small solutions (n,m,n!)", solutions)

N = 2**25
lo, _ = log_interval(2)
_, hi = log_interval(10, 48)
assert lo > F(693, 1000) and hi < F(2303, 1000)
assert (25*lo-1)/2 > 8*F(1000081, 10**6) + 2_000_000*hi/N
assert F(3, 100)*25*lo > F(1, 2)
print("Logarithm margins for the weak bounds passed")
print("Prime and survivors among 0 <= n <= 2^25")
with tempfile.TemporaryDirectory() as directory:
    exe = Path(directory) / "triangular"
    src = Path(__file__).resolve().with_name("triangular.cpp")
    subprocess.run(["c++", "-O3", "-std=c++17", str(src), "-o", str(exe)], check=True)
    result = subprocess.check_output([str(exe)], text=True)
    lines = result.splitlines()
    assert len(lines) == 27 and lines[-1] == "Remaining indices 0 1 3 5"
    for line in lines[:-1]:
        p, count = map(int, line.split())
        assert N < p < 2*N and prime(p) and 4 <= count <= N+1
    print(result, end="")

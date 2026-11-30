"""Finite controls for arithmetic signs at 3, 19 and the X_0(57) cusp square."""
import argparse
import subprocess
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, isqrt


def require(truth, message):
    if not truth:
        raise ValueError(message)


def legendre(value, prime):
    residue = pow(value, (prime - 1) // 2, prime)
    return -1 if residue == prime - 1 else residue


def signature(value):
    return (1 if value % 4 == 1 else -1, legendre(value, 3), legendre(value, 19))


def is_prime(value):
    return value >= 2 and all(value % d for d in range(2, isqrt(value) + 1))


def dynatomic_points(parameter, ell):
    c = -(parameter + 3) * pow(4, -1, ell)
    roots = {x for x in range(ell) if (x*x + x + c + 1) % ell == 0}
    exact = set()
    for x in range(ell):
        following = (x*x + c) % ell
        if following != x and (following*following + c) % ell == x:
            exact.add(x)
    return roots, exact


def trace_from_points(twist, ell):
    ysquares = Counter((y*y) % ell for y in range(ell))
    affine = sum(ysquares[(twist*(4*x**3-4*x*x-8*x+9)) % ell] for x in range(ell))
    return ell - affine  # Include a unique point at infinity.


def congruences_and_traces():
    census = Counter()
    for a in range(228):
        if gcd(a, 228) != 1:
            continue
        signs = signature(a)
        census[signs] += 1
        for ell, sign in zip((3, 19), signs[1:]):
            roots, points = dynatomic_points(a, ell)
            require(roots == points and len(points) == 1 + sign, (a, ell, points))
            require(trace_from_points(1, ell) == -1, ("base trace", ell))
            require(trace_from_points(a, ell) == -sign, ("twisted trace", a, ell))
    require(len(census) == 8 and set(census.values()) == {9}, census)
    for ell in (3, 19):
        roots, points = dynatomic_points(ell, ell)
        require(len(roots) == 1 and not points, ("ramified collision", ell))
    require(signature(17) == (1, -1, 1) and signature(29) == (1, -1, -1),
            "same list, same mod 3, opposite root signs")
    require(signature(43) == (-1, 1, 1), "negative-address rail square control")
    require(signature(5) == (1, -1, 1), "exceptional rational fixed points")
    print("All 72 unit classes mod 228: 9 per ordered sign triple.")
    print("Both local orbit counts and both singular cubic point counts checked for every class.")


def cusp_divisors():
    ds = (1, 3, 19, 57)
    orders = {}
    for s, t in product((1, -1), repeat=2):
        if s == t == 1:
            continue
        vector = [s**int(d % 3 == 0) * t**int(d % 19 == 0) for d in ds]
        eigenvalue = (3+s)*(19+t)
        image = [sum(57*gcd(c, d)**2//(c*d)*v for d, v in zip(ds, vector)) for c in ds]
        require(image == [eigenvalue*v for v in vector], (s, t, image))
        for ell, sign in ((3, s), (19, t)):
            toggle = [d//ell if d % ell == 0 else d*ell for d in ds]
            require([vector[ds.index(d)] for d in toggle] == [sign*v for v in vector],
                    ("partial Atkin-Lehner", ell, s, t))
        order = eigenvalue // gcd(eigenvalue, 24)
        exponent = [24*order*v//eigenvalue for v in vector]
        orders[s, t] = order
        require(sum(exponent) == 0 and
                sum(d*r for d, r in zip(ds, exponent)) % 24 == 0 and
                sum((57//d)*r for d, r in zip(ds, exponent)) % 24 == 0,
                ("eta congruences", s, t))
        for ell in (3, 19):
            require(sum(r for d, r in zip(ds, exponent) if d % ell == 0) % 2 == 0,
                    ("trivial eta character", s, t, ell))
        require(all(Fraction(24*m, eigenvalue).denominator > 1 for m in range(1, order)),
                ("smaller eta exponent", s, t))
    require(orders == {(-1, 1): 5, (1, -1): 3, (-1, -1): 3}, orders)
    print("Cusp eigenvectors, Atkin-Lehner toggles and eta-order certificates (5, 3, 3) checked.")


def integer_cycles(c):
    bound = abs(c) + 2  # Beyond it x^2+c>|x| for either sign.
    seen = set()
    cycles = set()
    for x in range(-bound, bound + 1):
        path = {}
        while abs(x) <= bound and x not in seen and x not in path:
            path[x] = len(path)
            x = x*x + c
        if x in path:
            cycles.update(v for v, i in path.items() if i >= path[x])
        seen.update(path)
    return cycles


def orbit_controls():
    for p in range(3, 1000, 2):
        if p % 4 == 1 and is_prime(p):
            expected = {-1, 2} if p == 5 else set()
            require(integer_cycles(-(p + 3)//4) == expected, ("integer orbit", p))
    require(integer_cycles(-3) == {-2, 1}, "square discriminant p=9 gives rational two-cycle")
    print("All integral prime-parameter cases below 1000 and the nonprime p=9 control checked.")


def check_pari():
    # elltwist accepts a quadratic field's discriminant. Keep the base curve for d=1.
    parameters = [d for d in range(1, 229)
                  if all(d % (i*i) != 0 for i in range(2, isqrt(d) + 1))]
    script = ["E=ellinit([0,-1,1,-2,2]);"]
    for d in parameters:
        disc = d if d % 4 == 1 else 4*d
        curve = "E" if d == 1 else f"elltwist(E,{disc})"
        script.append(f'T={curve};print(ellrootno(T)," ",ellrootno(T,19));')
    result = subprocess.run(["gp", "-q", "-f"], input="\n".join(script) + "\n",
                            capture_output=True, text=True, check=True)
    require(not result.stderr.strip(), result.stderr)
    rows = result.stdout.splitlines()
    require(len(rows) == len(parameters), "complete PARI output")
    for d, row in zip(parameters, rows):
        global_sign, local_19 = map(int, row.split())
        inert = sum(legendre(d, ell) == -1 for ell in (3, 19))
        require(global_sign == -((-1)**inert), ("global root number", d))
        expected_19 = -1 if d % 19 == 0 else legendre(d, 19)
        require(local_19 == expected_19, ("local root number at 19", d))
    print(f"PARI global and 19-local signs verified on {len(parameters)} positive squarefree twists.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pari", action="store_true", help="also verify with PARI/GP")
    args = parser.parse_args()
    congruences_and_traces()
    cusp_divisors()
    orbit_controls()
    if args.pari:
        check_pari()

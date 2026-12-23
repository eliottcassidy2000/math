"""Two strong terminals for the primitive quintic gap. Uses PARI/GP."""
from math import gcd, prod
from subprocess import check_output

from chan_pak_golden_quintic_twins import readings
from chan_pak_prescribed_answer import read_code, strong
from chan_pak_splice_direct_dp import board, paths
from chan_pak_spliced_independent_apices import covers, slots
from chan_pak_two_apex_23_61 import transfer

CODES = ["101011111110101110111110111101111110",
         "110111111111101111101100111111110101"]
TERMINALS = [read_code(9, code) for code in CODES]
K = [(809, 17560, 177435), (809, 17560, 177675)]


def coefficients(x, reverse=False):
    digits = [int(y) for y in bin(x)[2:]]
    w = digits+[2] if reverse else [2*i for i in digits]+[1]
    p, t = 0, x
    while t > 1:
        t, bit = divmod(t, 2)
        p += bit*(t+t%2)
    row = ((1-p-2*x, 1-p+4*x, 2*x) if reverse else
           (1-p-x-x%2, 2-p+2*x, 2*x))
    assert row == transfer(w)[1:]
    return w, row


def pair(row, multiplier=(1, 1, 1)):
    return [sum(a*b*c for a, b, c in zip(row, k, multiplier)) for k in K]


def verify():
    for t, k in zip(TERMINALS, K):
        assert strong(t) and slots(tuple(t)) == k
    a, b = [list(readings(t, 9)) for t in TERMINALS]
    for z, (p, q) in enumerate(zip(a, b), 1):
        assert q-p == 2*z*(z*z-1)*(z*z-4)
    for x in range(1, 257):
        w, row = coefficients(x)
        small = pair(row)
        assert small[1]-small[0] == 480*x
        if x <= 4:
            for t, target in zip(TERMINALS, small):
                r = board(w, t)
                assert strong(r) and paths(r) == target
    lo, hi = covers(), covers(1)
    assert hi == tuple(7*y for y in lo)
    h, k, z = lo
    assert gcd(809*h+17560*k, 480*z) == 1
    assert gcd(215*h, 13568*k, 117*2259*z) == 5
    assert gcd(1917*h, 32376*k, 278919*z) == 68799
    fixed = 15*(809+17560)*(809*h+17560*k)
    assert gcd(86381, fixed) == 1
    for x in (21649, 86381, 339757397):
        w, row = coefficients(x, reverse=x == 21649)
        base, scaled = pair(row), pair(row, lo)
        assert scaled[1]-scaled[0] == 480*x*z
        assert pair(row, hi) == [7*y for y in scaled]
        primes = list(scaled)
        if x != 21649:
            primes += base
            assert gcd(fixed, prod(primes)) == 1
        if x == 339757397:
            assert not x & (2*x)
            assert not any(a & b for a, b in zip(w, w[1:]))
        else:
            primes.append(x)
        data = "print(" + " && ".join(f"isprime({p})" for p in primes) + ")\n"
        assert check_output(["gp", "-fq", "-s", "128M"], input=data, text=True).strip() == "1"
        print("x", x, "coefficients", row, "scaled digits", [len(str(p)) for p in scaled])
        print("certified primes", primes)


if __name__ == "__main__":
    verify()

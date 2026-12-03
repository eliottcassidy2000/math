"""Verify actual fifth-cell averages and numerically inspect crossing reconstruction."""

from math import log, sqrt
from pathlib import Path
import sys

from flint import arb, ctx

PRIOR = Path(__file__).resolve().parent.parent / "growing_abc_prime_repair_20261203"
sys.path.insert(0, str(PRIOR))
from holtz_sampling_check import prime_powers, require
from abc_pairing import primes_through, fib_test


def main():
    ctx.prec = 128
    cells = 10
    limit = (cells+1)**5
    jumps = prime_powers(limit)
    eligible = {p: (4 if fib_test(p) else -1) for p in primes_through(limit)}
    all_prefix = arb(0)
    weighted = arb(0)
    means = {}
    for j in range(1,cells+1):
        a, b = j**5, (j+1)**5
        # Endpoints of the uncentered smoothed statistic.
        before = weighted - all_prefix/a
        cumulative = all_prefix
        prev = a
        area = arb(0)
        for n in range(a+1,b+1):
            if n not in jumps:
                continue
            area += cumulative * (1/arb(prev)-1/arb(n))
            cumulative += jumps[n]
            weighted += jumps[n]/n
            prev = n
        area += cumulative * (1/arb(prev)-1/arb(b))
        all_prefix = cumulative
        after = weighted - all_prefix/b
        require((before + area).overlaps(after), ("fifth secant",j))
        means[a] = float((after-before)/(1/arb(a)-1/arb(b)))

    # For each cutoff n, update the two partial summation integrals over [n-1,n].
    # The control with the true weighted prime prefix recovers the exact signed count.
    D = 0
    S = full = higher = exact_area = proxy_area = last_s = last_proxy = 0.0
    moment = {}
    for n in range(2,limit):
        if n > 2:
            delta = 1/log(n-1)-1/log(n)
            exact_area += last_s*delta
            proxy_area += last_proxy*delta
        if n in jumps:
            jump = float(jumps[n])
            full += jump
            if n not in eligible:
                higher += jump
        if n in eligible:
            S += eligible[n]*log(n)
            D += eligible[n]
        require(abs(full-higher-S) < 1e-7 and abs(S/log(n)+exact_area-D) < 1e-7,
                ("prime-power removal and partial summation", n))
        a = max(v for v in means if v <= n)
        last_s, last_proxy = S, means[a]-higher
        predicted = last_proxy/log(n)+proxy_area
        band = 1 << (n.bit_length()-1)
        m = moment.setdefault(band,[0.0,0])
        m[0] += (predicted-D)**2
        m[1] += 1
    print("Ten independently integrated prime-power secants through 11^5 agree.")
    print("Finite RMS of the signed-count proxy at integer cutoffs (illustrative)")
    print([(a,round(sqrt(moment[a][0]/moment[a][1]),3)) for a in (256,4096,65536)])


if __name__ == "__main__":
    main()

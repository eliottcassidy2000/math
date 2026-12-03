"""Verify the norm-grouped ideal convolution (mu*log N) chi symbolically."""
from math import comb
from pathlib import Path
import sys

prior = Path(__file__).resolve().parent.parent / 'growing_abc_prime_repair_20261203'
sys.path.insert(0, str(prior))
from holtz_sampling_check import fib_pair


def coefficients(p, k):
    # Coefficients of L and 1/L, and the power trace; k >= 1.
    if p == 5:
        return 0, 0, 0
    if p % 5 == 1:
        if fib_pair((p-1)//5,p)[0] == 0:
            return comb(k+3,3), (-1)**k*comb(4,k) if k<=4 else 0, 4
        return int(k%5==0)-int(k%5==1), int(k<=4), 4 if k%5==0 else -1
    if p % 5 == 4:
        return (1+k//2 if k%2==0 else 0), {2:-2,4:1}.get(k,0), 4 if k%2==0 else 0
    return int(k%4==0), -int(k==4), 4 if k%4==0 else 0


def main():
    limit = 16384
    factors = [{} for n in range(limit+1)]
    for p in range(2,limit+1):
        if factors[p]:
            continue
        power = p
        while power<=limit:
            for n in range(power,limit+1,power):
                factors[n][p] = factors[n].get(p,0)+1
            power *= p

    direct = [1]*(limit+1)
    inverse = [1]*(limit+1)
    for n in range(2,limit+1):
        for p,k in factors[n].items():
            a,b,_ = coefficients(p,k)
            direct[n] *= a
            inverse[n] *= b

    # Track each formal log p separately; this calculation uses integers only.
    formal = [{} for n in range(limit+1)]
    for d in range(1,limit+1):
        if not inverse[d]:
            continue
        for e in range(2,limit//d+1):
            t = inverse[d]*direct[e]
            if not t:
                continue
            row = formal[d*e]
            for p,k in factors[e].items():
                row[p] = row.get(p,0)+k*t
    # Moving the logarithm onto the inverse coefficients gives the same stream
    # because (1/L)' times L is -L'/L.
    reversed_logs = [{} for n in range(limit+1)]
    for d in range(2,limit+1):
        for e in range(1,limit//d+1):
            weight = -inverse[d]*direct[e]
            if weight:
                row = reversed_logs[d*e]
                for p,k in factors[d].items():
                    row[p] = row.get(p,0)+k*weight
    for n in range(1,limit+1):
        observed = {p:c for p,c in formal[n].items() if c}
        expected = {}
        if len(factors[n])==1:
            p,k = next(iter(factors[n].items()))
            trace = coefficients(p,k)[2]
            if trace:
                expected[p] = trace
        moved = {p:c for p,c in reversed_logs[n].items() if c}
        if moved != expected or observed != expected:
            raise ArithmeticError((n,observed,expected))
    print("All symbolic log-prime coefficients agree through norm", limit)


if __name__=='__main__':
    main()

"""Ball enclosures of the genuine dyadic fifth-sample moments up to 32^5."""
from bisect import bisect_left
from math import isqrt
from pathlib import Path
import sys
from flint import arb, ctx

prior = Path(__file__).resolve().parent.parent / "growing_abc_prime_repair_20261203"
sys.path.insert(0, str(prior))
from holtz_sampling_check import fib_pair


def main():
    ctx.prec = 120
    ends = [j**5 for j in range(1,33)]
    limit = ends[-1]
    small = isqrt(limit)
    primes = bytearray([1])*(limit+1)
    primes[:2] = bytes(2)
    for p in range(2,small+1):
        if primes[p]:
            primes[p*p::p] = bytes((limit-p*p)//p+1)

    reciprocal = [1/arb(b) for b in ends]
    jump = [arb(0) for b in ends]
    inside = [arb(0) for b in ends]
    eligible = split = 0
    for p in range(2,limit+1):
        if not primes[p] or p==5:
            continue
        ap = p%5
        if ap==1:
            eligible += 1
            is_split = fib_pair((p-1)//5,p)[0]==0
            split += int(is_split)
        elif p>small:
            continue
        n, k = p, 1
        logp = arb(p).log()
        while n<=limit:
            if ap==1:
                trace = 4 if is_split or k%5==0 else -1
            else:
                order = 2 if ap==4 else 4
                trace = 4 if k%order==0 else 0
            if trace:
                j = bisect_left(ends,n)
                weight = trace*logp
                jump[j] += weight
                inside[j] += weight*(1/arb(n)-reciprocal[j])
            n *= p
            k += 1
    if (eligible,split)!=(515740,103053):
        raise ArithmeticError(("independent prime-prefix census",eligible,split))

    B = [arb(0)]
    prefix = arb(0)
    for j in range(1,32):
        delta = prefix*(reciprocal[j-1]-reciprocal[j])+inside[j]
        norm = 2*(reciprocal[j-1].sqrt()-reciprocal[j].sqrt())
        B.append(delta/norm-1)
        prefix += jump[j]

    print("J  sum |B_j|/j             sum |B_j|^2/j")
    for J in (1,2,4,8,16):
        first = sum(abs(B[j])/j for j in range(J,2*J))
        second = sum(B[j]**2/j for j in range(J,2*J))
        if not (first.rad() < arb("1e-17") and second.rad() < arb("1e-17")):
            raise ArithmeticError("moment enclosures too wide")
        print(J, first.str(14), second.str(14))
    all_first = {J:sum(abs(B[j])/j for j in range(J,2*J)) for J in range(1,17)}
    winner = max(all_first,key=lambda J: float(all_first[J]))
    if not all(all_first[winner]>value for J,value in all_first.items() if J!=winner):
        raise ArithmeticError("largest first moment not isolated")
    print("Largest first moment for all 1 <= J <= 16:",winner,all_first[winner].str(16))
    print("Eligible and split primes:",eligible,split)


if __name__=="__main__":
    main()

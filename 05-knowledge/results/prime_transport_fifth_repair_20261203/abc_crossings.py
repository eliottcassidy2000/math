"""ABC-constrained prime transport and exact finite decoding on a fifth-power cell."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path
import sys

PRIOR = Path(__file__).resolve().parent.parent / "growing_abc_prime_repair_20261203"
sys.path.insert(0, str(PRIOR))
from abc_pairing import check, fib_test, primes_through, state, word_prefix


def class_key(p, length, word):
    return (state(p-1), word[p-1:p-1+length])


def true_crossings(primes, weights, word):
    expected = []
    for memory in (0,1,5,21,55,144):
        sub = Counter()
        for p in primes:
            sub[class_key(p,memory,word)] += weights[p]
        deficit = sum(sub.values())
        restricted = sum(abs(d) for d in sub.values())
        counterflow = min(sum(max(0,d) for d in sub.values()),
                          sum(max(0,-d) for d in sub.values()))
        check(restricted == abs(deficit) + 2*counterflow, "two-way crossing decomposition")
        expected.append((memory,len(sub),restricted))
    check(all(b[2]>=a[2] for a,b in zip(expected,expected[1:])), "nested costs")
    print("At a million (memory, occupied records, minimum restricted crossings):", expected)
    print("Unrestricted minimum:", abs(sum(weights.values())))
    return expected


def cell_gain(p, a, b):
    coeff = Fraction()
    v, k = p, 1
    while v < b:
        if k % 5:
            next_ = max(Fraction(), Fraction(1,v)-Fraction(1,b))
            prev = max(Fraction(), Fraction(1,v)-Fraction(1,a))
            coeff += next_ - prev
        v *= p
        k += 1
    return 5*coeff


def decode_fifth_cell():
    from flint import arb, ctx
    ctx.prec = 150
    a,b = 2**5,3**5
    primes = primes_through(b-1)
    gains = []
    for p in primes:
        q = cell_gain(p,a,b)
        check(q>0, "positive rational coefficient")
        gains.append(arb(q.numerator)*arb(p).log()/q.denominator)
    # Independent data source: fixed-point counts of the quintic, directly in F_p.
    roots = [sum((x**5-5*x**3+5*x-3)%p==0 for x in range(p)) for p in primes]
    check(all(r in (0,5) for r in roots), "eligible local factorizations")
    measured = sum(w for w,r in zip(gains,roots) if r==5)
    matches = []
    for flags in product((0,1), repeat=len(primes)):
        v = sum((w for w,f in zip(gains,flags) if f), arb(0))
        if v.overlaps(measured):
            matches.append(tuple(p for p,f in zip(primes,flags) if f))
    check(matches == [tuple(p for p in primes if fib_test(p))], "decode all primes below 243")
    print("Single decoded fifth increment (32,243], assignments, split:", 2**len(primes), matches)


def collision(primes, word):
    from flint import arb, ctx
    ctx.prec=150
    a,b,m=13**5,14**5,21
    leaves=defaultdict(list)
    for p in primes:
        if a<p<b:
            leaves[class_key(p,m,word)].append(p)
    key, leaf = max(leaves.items(),key=lambda r:len(r[1]))
    k=len(leaf)//4
    first,last=leaf[:k],leaf[-k:]
    difference=arb(0)
    for p,q in zip(first,last):
        for sign,r in ((1,p),(-1,q)):
            v=cell_gain(r,a,b)
            difference += sign*arb(v.numerator)*arb(r).log()/v.denominator
    check(difference>0, "two alternatives distinct")
    check(difference < 5*k*(b-a)*arb(b).log()/a**2, "readout ceiling")
    check(all(class_key(p,m,word)==key for p in first+last), "single ABC leaf")
    print("Fifth sample witness: cell, leaf size, changed positives, prefix difference, increment difference:",
          (a,b),len(leaf),k,5*k,difference)


if __name__=="__main__":
    primes=primes_through(1_000_000)
    weights={p:4 if fib_test(p) else -1 for p in primes}
    word=word_prefix(1_000_150)
    true_crossings(primes,weights,word)
    decode_fifth_cell()
    collision(primes,word)

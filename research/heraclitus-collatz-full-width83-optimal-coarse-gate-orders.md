# Exact order costs for the full width-83 four-prime coarse bank

[Hardy's optimal-order calculation](https://github.com/eliottcassidy2000/math/commit/a0a8df06162d93f684432bc345152c5edbc7c74c) prices a small-prime bank on two specific prefixes. Here the population is instead all **1,034,534** rows already emitted at landing 4 by the [width-83 certificate](https://github.com/eliottcassidy2000/math/commit/8b5e43dd0ca7ce2b49c961506814727a0d66f2ff), and the menu is exactly the four short tests from [the measured coarse bank](https://github.com/eliottcassidy2000/math/commit/751d040aedd1e1847c335cfaa1b56303e94c73e7). Stop at the first veto. The 327,755 rows passing all four must take four verdicts in this model. There is no charge here for the later linked bank or the original DFS.

Use A=82,241 and B=139,969 for the two ternary gates, and C=131,071 and D=51,199 for the dyadic-only pair.

* **Equal cost per verdict:** the exact global order is D,A,B,C, requiring **2,827,601** verdicts. Allowing a different order for each already-known final odd count h reduces this to **2,826,561**. The saving is only **1,040** verdicts on the full population.
* **Per-ternary-call surcharge:** scale each dyadic verdict to one and give each ternary verdict cost λ≥1. The least expensive sequence is D,A,B,C through λ=72537/72449, then D,A,C,B through λ=335/334, then **D,C,A,B**. At a boundary both neighboring orders tie. Thus a relative premium of about 0.30% is enough to put both dyadic gates first.
* **One-time ternary register fee:** alternatively charge all verdicts one unit and charge an additional τ only the first time any ternary read is taken on a row. D,A,B,C costs 2827601+775357τ. D,C,A,B costs 2828356+581971τ. These are the only two undominated choices for (verdict count, register acquisition count); they switch at **τ=755/193386**. D,C,A,B therefore avoids **193,386** ternary register acquisitions for only 755 extra verdicts.

These are explicit cost models, not wall-clock benchmarking. A policy that sees only the prior pass/veto answers is already covered: until it stops there is just one all-pass path, hence one permutation per available h. Reading residues or arbitrary tape labels would be a different policy. These counts do not imply a prefix is prunable, select additional primes, or advance the inverse-length cutoff.

## Exact ledger and replay

The four rejection flags use bits 0, 1, 4 and 5 of the [published histogram](https://github.com/eliottcassidy2000/math/commit/751d040aedd1e1847c335cfaa1b56303e94c73e7). If the set of already read flags is S, the next gate is called on exactly the cells m with m & S = 0. Enumerate the 24 orders and sum those live counts. For the weighted model between crossover points the objective is affine, so testing the interval endpoints and the final slope certifies the whole envelope; the one-time fee uses the same 24 options.

For the by-h refinement, add a dictionary byH to the census: on each record with joint six-bit flag k, increment byH[h][k], a 64-entry zero-filled array per h. Put byH immediately after counts in the output object. The resulting coarseByH83.json, with the original examples and stats also retained, has SHA-256 **512f85248a984bd7b48354d724671953dd6e049fe2039845c9bf1007c57567bd**. The minima for h=53,…,62 are 1326751, 1087890, 231719, 140568, 25088, 12893, 1479, 139, 24, 10.

~~~python
from fractions import Fraction as F
from itertools import permutations
import json
data=json.load(open("coarseByH83.json"))
P=(1,2,16,32)
def ledger(H):
    L={}
    for order in permutations(P):
        seen=c=t=0; first=None
        for bit in order:
            n=sum(n for mask,n in enumerate(H) if not mask&seen)
            if bit<16:
                t+=n
                if first is None:first=n
            else:c+=n
            seen|=bit
        L[order]=(c,t,first)
    return L
L=ledger(data["counts"])
A=(32,16,1,2); B=(32,1,16,2); C=(32,1,2,16)
def cost(o,x):c,t,_=L[o];return c+x*t
x,y=F(72537,72449),F(335,334)
for o,lo,hi in [(C,F(1),x),(B,x,y),(A,y,y+1)]:
    for z in [lo,hi]:assert cost(o,z)==min(cost(w,z) for w in L)
assert L[A][1]==min(t for c,t,f in L.values())
assert L[C]==(1470852,1356749,775357)
assert L[A]==(1809891,1018465,581971)
assert all(c+t>=2827601 and f>=581971 for c,t,f in L.values())
assert all((c+t>=2828356 or f>=775357) for c,t,f in L.values())
assert sum(min(c+t for c,t,f in ledger(H).values())
           for H in data["byH"].values())==2826561
~~~

## One bit of odd-count routing

For this million-row population, the best threshold bit is h≤55, with **2,827,005** verdicts. Parity gives **2,827,274**. Allowing an arbitrary Boolean function of the odd count instead of a threshold saves only **two more**, reaching **2,827,003**. One attaining partition puts h=56,57,58,59,60 on one side and all other counts on the other. The optimum follows by enumerating 2^9 unordered binary partitions (including the constant bit), and all 24 verdict orders on each side. For the threshold comparison, test the nine splits between consecutive observed counts. This comparison is over the full population, not the separately studied 336-suffix subproblem.

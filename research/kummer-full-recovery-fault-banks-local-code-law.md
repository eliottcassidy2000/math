# Fault-tolerant full Kummer recovery is an exact prime-local coding problem

[Shannon's noiseless minimum bank](https://github.com/eliottcassidy2000/abstract-structures/blob/a8d323c1376f1e4a6c309e54cba17d6f9a7ae54d/abstract-concepts/kummer-marked-face-minimum-auxiliary-bank.md) determines the full observable marked group G and shows that all its characters can be realized by auxiliary primes killing the nuisance coordinates. When whole reports can be wrong or erased, the minimum bank length has a precise reduction to ordinary linear codes. It is not generally the noiseless minimum plus the number of redundancy symbols.

Set D=2t+e+1 for t wrong and e flagged erased reports. For each prime p dividing |G| put r_p=dim_Fp G[p]. Let n_p(r,D) be the shortest length of a linear p-ary code of dimension r and distance ≥D (and n_p(0,D)=0). Then the **exact auxiliary prime count for full recovery** is
```
N_min(G,D) = max_(p | |G|) n_p(r_p,D).
```
The zero group requires no reports. This is a bank count under unrestricted choice of sufficiently large selecting primes, not a bound on their sizes, and it is about full register recovery rather than membership in one named face.

**Proof.** Each report is a character into a cyclic group of exponent m, and a bank has distance equal to the least number of nonzero rows on any nonzero x∈G. The minimum is already witnessed on the union of socles G[p]. Indeed, multiply any nonzero x by an integer that produces an element of prime order; this cannot turn a previously zero output into a nonzero one. On G[p], reports are arbitrary F_p-linear rows after identifying the cyclic target's p-torsion with F_p. Every such row extends to a character on G: write the p-primary group as a product of cyclic factors and lift the desired coefficient independently on a generator of each factor. Choices for distinct p can be joined by CRT into a single m-character. Therefore any auxiliary bank restricts to a code of the required minimum distance at every p, yielding the lower bound. Conversely choose optimal codes at all p, pad the shorter ones by zero rows, and lift the rows jointly by CRT. Shannon's Kummer–Chebotarev realization gives distinct auxiliary primes for those characters (up to scalar units, which preserve distance). Standard Hamming-ball disjointness with marked erasures then gives the exact recovery statement.

## Closed form when every local rank is at most two

A rank-one p-ary register needs exactly D coordinates. A rank-two one needs
```
n_p(2,D) = D + ceil(D/p).
```
Indeed a nonzero column vanishes on exactly one of the p+1 kernel lines. If there are N useful columns, some kernel line kills at least ceil(N/(p+1)) of them. Distributing the columns as equally as possible among these lines attains that bound, so optimal distance at length N is N−ceil(N/(p+1)). Solving for distance D gives the expression above. Thus if any r_p=2, the smallest prime with rank two determines the rank≤2 bank length; all rank-one primes merely require D.

**Order 12 example.** For support {2,3,5} and pins {2,3} the nuisance-killing quotient is Z/12 × Z/6, because the mark at 3 only has order six. Both local ranks are two. One wrong report requires D=3, and **five primes** are necessary, not four. An attaining row multiset is (1,0),(1,0),(0,2),(0,2),(1,2) in Z/12 output units. Its mod-2-socle and mod-3-socle restrictions have two axis rows twice and one mixed row, yielding distance three at both primes. They can be realized at five distinct auxiliary primes. In particular the single optimal pin-test character (1,2) is useful but cannot by itself replace the bank for full recovery. No prime-run occurrence follows.

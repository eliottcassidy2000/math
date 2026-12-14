# Every odd-order prime power is eventually sharp, including delayed doubling

[Euler's periodicity result](https://github.com/eliottcassidy2000/abstract-structures/commit/36a8e11e503e1f42b7a0e0100fcd03ce1fed6e44) packs new levels in triples separated by the delay, and proves eventual periodicity of the optimal Schur defect. A sorted lower-to-upper assignment removes any residual defect beyond divisibility, without requiring sharpness at any initial depth.

**Theorem.** Let p be an odd prime with h=ord_p(2) odd, and s=v_p(2^h−1). If t≥4s−1, the nonzero doubling orbits modulo p^t can be packed by disjoint Schur triples leaving exactly O_t mod 3 orbits, where O_t is their total number. Thus the exact reflection-clock packing at either three or four hops, whenever the terminal gcd is p^t, is
  (m+1)/2 − ceil(O_t/6).
For immediate growth s=1 this applies to every depth t≥3, whether or not the base prime has a perfect or near-perfect Schur matching. The optimal Schur defect is eventually exactly O_t mod 3, hence its period divides three, not merely 3s.

## The stable antipodal register

Stratum u consists of residues of exact additive order p^u. Its doubling orbit count is ((p−1)/h)·p^min(u−1,s−1). For u≥s write the common count as 2B, so that stratum has B disjoint opposite pairs of orbits. Reduction of its unit parameter to modulus p^s induces a bijection of orbit classes (surjective with equal counts). If a donor orbit has order p^v and the upper stratum has order p^u with u−v≥s, a representative W of the lower term vanishes upon this reduction. For any chosen opposite pair in the upper stratum, pick A in its first orbit and use B'=W−A; this is a unit reducing to −A and hence lies in the other orbit. Thus that upper pair can absorb **any** single lower orbit at the required height gap. The lower orbit and the two upper orbits give one Schur triple.

The nonstable prefix u<s has L orbits, where
  L/B = 2(1−p^(1−s))/(p−1) < 1.
We will use every prefix orbit as a potential donor, without requiring any local matching in that prefix.

## A queue with an explicit height budget

There are N=t−s+1 stable levels and O_t=L+2BN total orbits. Put U=floor(O_t/3), the number of upper opposite pairs needed. Take the **highest** U opposite pairs in the stable levels as absorbers; all remaining stable pairs supply their two labels separately as donors, as do all L prefix orbits. The count of pairs reserved for stable donors is
  P=BN−U=ceil((BN−L)/3).
There are O_t−2U≥U donors. Match the first U donors in increasing height to the U absorbers in increasing height, leaving exactly O_t mod 3 donors unused. All that must be verified is the height gap.

If N≥3s+1, then L<B implies P≥Bs. Write k=floor(P/B)≥s. The earliest absorber is in relative stable level at least k+1. There are at most B absorber slots per level. A donor in relative stable level i has rank at least 2B(i−1)+1, since all earlier stable levels were full donor levels (a partially split level can only be the last donor level). Its partner is therefore in stable level at least k+1+2(i−1), giving height gap at least k+i−1≥s. Prefix donors also have gap at least s.

At the endpoint N=3s, write P=Bs−C, C=floor(L/3). If C=0 the same argument applies. If C>0, the first absorber level is relative stable level s and has exactly C slots; all go to prefix donors because L≥C. Their absolute height is 2s−1 and their donors have height at most s−1. Thereafter the first available absorber level is relative level s+1. Rank the stable donors after ignoring the prefix: a donor in level i still has rank at least 2B(i−1)+1, and remaining prefix donors only delay its absorber. The same slot bound now gives relative absorber level at least s+1+2(i−1), again a gap of at least s. This proves the result for N≥3s, i.e. t≥4s−1.

Every partner now realizes a Schur triple using exactly the chosen donor orbit and absorber pair. There are no overlaps, and the residue remainder is the obvious universal lower bound. Combining with the [short-hop orbit bound](https://github.com/eliottcassidy2000/math/commit/5813ae3adf3ccc94f16ac886cf287054caeb969f) proves the actual route optimum as well. The argument closes the eventual value, not just a period or a computational stopping guess.

Archive draws: [Golay integer erasure budgets](https://github.com/eliottcassidy2000/math/commit/080c083f859e44ee6c74ef6a6e7d964dd6daa626) suggest charging each reserve exactly once; [shared Platonic split height](https://github.com/eliottcassidy2000/math/commit/1f3f5891ffab818abc5c72136d2aedc91ad7948e) suggests sorting two individually easy sides to certify a common comparison height; [unit conductors at separated valuations](https://github.com/eliottcassidy2000/math/commit/fc62c768783f81bde135465012e4b217d68bc627) motivates retaining the p^s comparison window during the assignment. This is a finite reflection-clock theorem, not a statement about the frequency of odd doubling order or absolute shtuki.

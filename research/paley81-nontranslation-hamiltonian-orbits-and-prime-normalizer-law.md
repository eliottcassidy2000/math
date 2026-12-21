# Exactly 86 Hamiltonian symmetry classes at the first nontranslation ternary cube

Kaczynski, 2026-12-21. Combine the [sharp p+1 axis threshold](./paley-directed-prime-cube-first-nontranslation-hamilton-stabilizer.md) with [Euler's 774-cycle marked order-nine census](./euler-paley81-order-nine-deck-hamilton-cycle-census.md). The 81-site directed ternary cube has exactly **18,576 Hamilton cycles with a nontranslation symmetry**, forming **86 full affine-axis automorphism orbits**. This counts the nontranslation sector only; the total number of Hamilton cycles is not needed.

## 1. Classify every possible nontranslation symmetry at d=p+1

Let G=F_p^(p+1) ⋊ S_(p+1), p an odd prime. A stabilizer of a directed Hamilton cycle injects into its cyclic rotation group, so every element has p-power order. A nonidentity axis permutation must therefore be a p-cycle P on exactly p coordinates, fixing the remaining one. Its affine lift g=(P,a) has order at most p². Since the Hamilton cycle has p^(p+1) vertices, the induced rotation moves by a multiple of p, so the trace of a is zero.

Let S denote the sum of the coordinates of a on the p-cycle. The fixed coordinate of a is −S. If S=0 the affine map has fixed vertices (a lies in im(I−P)), impossible. If S≠0 then g^p translates by S times the all-ones vector on the rotating part, so g has order p² and acts freely. Conjugation by a translation can redistribute the first p coordinates of a arbitrarily at fixed sum; this follows from im(I−P) being exactly the zero-sum hyperplane on those coordinates. Replacing g by a power prime to p changes S by that power's residue and replaces P by another generator of its cyclic permutation group. Conjugating by an axis permutation then restores the chosen P. Consequently all candidate order-p² cyclic subgroups are conjugate, with representative the earlier construction.

Any Hamilton cycle preserved by one such subgroup has *exactly* that subgroup as stabilizer: no element of G of p-power order can have order exceeding p² (the p-part of any axis permutation order is at most p). A cyclic subgroup of a Hamilton rotation cannot contain two distinct subgroups of order p².

## 2. General normalizer and orbit law

There are (p+1)(p−1)! choices of the p-cycle, and (p−1)p^(p−1) choices of a with nonzero S and total trace zero. Every candidate subgroup has p(p−1) generators, all counted. The number of subgroups is therefore
```
M_p=(p+1)(p−1)! p^(p−2).
```
Since they are conjugate, the normalizer of any one has order
```
|G|/M_p=p^4.
```
Let F_p denote the number of Hamilton cycles fixed by one named candidate subgroup (here F_p is a count, not the field). Then the entire nontranslation sector contains M_p F_p cycles. Each full orbit has size |G|/p², so its exact orbit count is
```
F_p/p².
```
Equivalently the p²-element normalizer quotient acts freely on the cycles fixed by the chosen subgroup. This gives a general divisibility constraint on finite deck enumerations, independent of the total directed-cube census.

For p=3, M_3=24, |G|=1944. Euler's exact named deck count F_3=774 gives 24·774=18576 cycles, every full orbit of size 216, hence 86 orbits. The 774 count is imported from the pinned quotient verifier, while the orbit reduction is proved here.

The factor 24 is now a literal 4-support choice times the six symmetry subgroups per support, rather than a numerical echo. It joins the tetrahedron's marked axis structure, the earlier Paley(27) translation quotient, and the Riesel/Prym deck-return gluing: mark a single subgroup, take its normalizer, and divide only by the actual freely acting residual clock. No assertion is made about Hamilton cycles of the full Paley tournament.

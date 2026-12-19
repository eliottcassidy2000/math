# Thirteen more valuation clocks on the 215 Pell branch

On [Hadamard's positive FCC orbit](https://github.com/eliottcassidy2000/math/commit/7ce381bf4831b4dda40b1eade1950582823004b4), (k,L)=M^j(43,157), M=[[241,66],[880,241]], a paired representation would have N=(25k²+5)/6 a sum of two squares. Using [Gauss's six residue classes for unseen inert primes](https://github.com/eliottcassidy2000/math/commit/54ab8026e15b109bafcce17630fd5708d980ccb9) to select candidates adds thirteen usable clocks to [Riemann's original six](https://github.com/eliottcassidy2000/math/commit/751516b23d1ff09f090c9d0f8c40e4bca260ccec). The exact exclusion density of this expanded bank is 0.737784613986... along the orbit, up from 0.696305820920... . It does not classify survivors or add a density among natural cube roots.

For each row p,t,J,B,C,D below, t is the state period modulo p, J is the complete list of hit indices for f(k)=25k²+5, M^t=I+p[[0,B],[C,0]] mod p², and D lists 50kBL mod p at those hits.
```
p   t   J                 B    C    D
863  216  20,29,128,137  672  330  367,496,367,496
743  31  1  552  673  190
547  137  35,119  117  466  206,341
1087  181  116,119  730  675  695,392
907  227  8,14  297  332  177,730
827  413  31,366  726  583  16,811
947  473  83,343  289  381  452,495
1187  593  119,181  1169  947  865,322
1283  641  281,375  19  681  709,574
1523  761  331,542  1262  1089  599,924
1723  431  29  16  1362  825
1787  893  148,631  604  1501  793,994
2027  1013  281,621  1494  1677  1971,56
```
All derivatives are nonzero. Along any marked phase j=r+tn, replacing n by n+p^a changes f modulo p^(a+2) by p^(a+1) times the nonzero listed derivative. This follows from the binomial expansion of (M^t)^(p^a); hence the successive higher valuation classes each retain exactly one of p lifts. The chance of odd valuation at such a phase is p/(p+1). No independence approximation is needed.

All new rows except p=863 have pairwise coprime products tp, also coprime to every old regular product and to 216·863. The frozen 7-clock depends only on j mod 3. The 863 row's four phases all lie in j=2 mod 3, disjoint from the frozen phase 1 and the 23 phase 0. This means it contributes directly to the initial disjoint union. The exact survival density for the entire bank is
```
 [25/72 − (4/216)·863/864] ×
 ∏_(p in all remaining independent rows)(1 − |J_p| p/(t_p(p+1))).
```
The independent rows are the original four p=67,107,163,347 and the last twelve above. The finite-depth densities multiply by ordinary CRT; the tail from truncating valuations vanishes. This proves the claimed exact bank density and lower-bounds the density of steps where a paired representation is impossible.

A useful counterexample to naive enlargement is p=263. Its mod-p period is 66, with hit phases 13 and 46, both already in the frozen 7 class. Regardless of its valuations it cannot improve the exclusion density. Thus Gauss's residue classes constrain *eligible* primes, but the phase mark determines whether a new prime detects anything not already excluded. This is analogous to the distinction between a valid residue detector and a new cut in the [marked observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). One concrete next test is to use conditional independence within old phases before choosing additional prime clocks, rather than rank candidates by their unconditioned hit fractions.

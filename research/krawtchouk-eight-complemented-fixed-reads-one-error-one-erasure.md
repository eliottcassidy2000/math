# Eight fixed signed Krawtchouk reads correct one error and one erasure

For every triangular marked cube dimension m≥10, **eight distinct weights are necessary and sufficient** to recover the shell j and its shared nonzero signed real amplitude with one arbitrary wrong report plus one flagged erasure, or with three flagged erasures. This is a fixed-bank theorem, not a statement about adaptive costs or prime realization.

Use the six-weight selection (e,o) from [the complete one-error theorem](https://github.com/eliottcassidy2000/math/blob/c9bb41338cead1a10a6227bf48ca47086ed3366f/research/krawtchouk-six-fixed-complement-pair-one-error-shell-reads.md): e=4 if m is square and e=2 otherwise; o=7 if 3m−2 is square and o=3 otherwise. Thus e is even, o is odd. The eight-weight bank reads *all complements*:
```
L={0,1,e,o},   B=L ∪ {m−c : c∈L}.
```
These are distinct: for m=10, L={0,1,2,3}, and all other m in range are ≥15. For m=66 the bank is {0,1,2,7,59,64,65,66}.

## Upper bound: two sign regimes handle different risks

Write ε=(−1)^j. The reports at c,m−c, after rescaling both by c!, are the pair (aP_c(u), εaP_c(u)), where P_c=c! K_c and u=m−2j. Fix two distinct parameters (j,a) and (j',a').

* If ε agrees, each pair contributes either zero or two Hamming differences. The restriction to the inherited six-weight bank already makes at least three differences. The full distance is even, hence at least four.
* If ε differs, a complementary pair agrees twice only when its low coefficient is zero for both shells. This cannot happen at c=0. At c=1 or the chosen odd c=o, the only possible zero is the middle: use either the elementary cubic formula (o=3) or the [triangular septic classification](https://github.com/eliottcassidy2000/math/blob/783f2322262d19125726f205057606c1c5cee3cf/research/krawtchouk-triangular-shell-six-seven-rigidity.md). Opposite ε cannot belong to the same middle. At c=e there are no zeros: the degree-two formula and nonsquare m handle e=2; the [triangular quartic classification](https://github.com/eliottcassidy2000/math/blob/378815c3e28be43b37169393d5e0720f3027797c/research/krawtchouk-quartic-triangular-shell-unique-five-blind-slots.md) has holes only at 66, which is nonsquare. Thus each of the four pairs supplies at least one difference.

So the distance is at least four, sufficient for 2e_fault+s<4. The logic is reusable: equal signs come with a doubled disagreement; opposite signs need each low read to avoid simultaneous zero, not to distinguish either input when stripped of sign.

## Lower bound and small cases

At any noncentral shell compare it with its reflection. Taking equal amplitudes makes them agree at every even weight; taking opposite amplitudes makes them agree at every odd weight. Distance four therefore requires at least four chosen weights of each parity, even if arbitrary degrees are available. The adversary distance bound applies to both one error plus one erasure and three erasures.

At positive triangular dimensions 1,3,6 even the full bank cannot correct one error. Dimension 1 has at most two reports. At m=3 the reflected endpoints with equal amplitude differ only at odd weights 1 and 3. At m=6, j=1 and j=5 with equal amplitude differ only at weights 1 and 5, as the cubic vanishes at both.

This concerns signed shell data with unknown shared amplitude, not the calibrated modular carry predicate. Distinct-degree complement pairs are actual additional reports, not rereading a damaged report.

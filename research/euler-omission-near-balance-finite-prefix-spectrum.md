# Every bounded near-balance band has a finite prefix dictionary

The [sharp first two near misses](https://github.com/eliottcassidy2000/math/blob/b9cada8995c95b1a149f7222ce1cca1d53c3307c/research/shannon-erdos-omission-sharp-near-balance-dyadic-gap.md) extend to any fixed rescaled defect band. In the marked reference model let L=m−2 and defect d=|2u−3v+2w|/v for v>0. List all named prefixes of positive length p ending in B whose output has u,v>0, and attach the score C=9(3/2)^p u/v. Keep repeated scores as separate named entries. Then the finite, nonzero limiting levels of (3/2)^L d are exactly this locally finite multiset, in the following precise sense.

Each prefix generates, for every L≥p+2, the word consisting of that prefix, L−p−1 repeats A, and one final B. Its scaled defect is exactly
```
        C / [1+C(2/3)^L].
```
Conversely, below any fixed rescaled bound K, every nonzero defect for sufficiently large L comes from a bounded-length prefix: it suffices to enumerate p with (9/10)(3/2)^p ≤ 2K. For a bound K not itself a limiting level, this gives the exact multiplicity in [0,K] for all sufficiently large L. At a level equal to K the corresponding values approach it from below and are included too.

Proof. By the linked terminal-pattern estimate, only a lone final switch after a repeat can have d<2/5. For nonzero d let p be the last switch before that run of repeats; the three admissible starting rows have either u=0 or v=0, and the repeats alone cannot create positive finite u/v. Each switch yielding positive finite t_p=u/v comes from the invariant ratio region, where t_p≥1/10. The ratio before the final switch is t=(2/3)^(L−p−1)t_p, and the exact defect is 6t/(1+6t). Substitution gives the formula and C≥(9/10)(3/2)^p. If the scaled defect is at most K and K(2/3)^L≤1/2, inversion gives C≤2K. There are only finitely many prefixes up to that cutoff; their exact ordering is preserved by the increasing rational transformation, including ties. The smallest limiting levels are 27/8 and 243/64, recovering the ratio 9/8. This describes the nonzero near-balance spectrum of the reference model, not finite omission boards.

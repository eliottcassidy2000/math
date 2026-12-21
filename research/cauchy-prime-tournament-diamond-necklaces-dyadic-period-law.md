# Prime-order cyclic tournaments: the dyadic period law for diamond necklaces

This extends the [level-11 A₁₀ calculation](https://github.com/eliottcassidy2000/math/blob/4eaca1dabd332f4211fabbae44faa6e9008325cf/research/cauchy-a000568-level-eleven-diamond-necklaces.md) to every odd prime, including p≡1 mod 4 where the old squares-versus-negation splitting is unavailable. It counts the vertex-transitive part of A000568, not all tournaments or all indecomposables.

Let p=2m+1, choose a multiplicative generator g of F_p^×, and use the m difference slots represented by 1,g,…,g^(m−1). A tournament invariant under translation is a sign sequence a_i, with the rule a_(i+m)=−a_i because g^m=−1. Translation isomorphism classes are the orbits of the shift induced by g, modulo simultaneous sign (negation). Indeed every vertex-transitive tournament of prime degree has an order-p automorphism. Any isomorphism between two cyclic presentations can be adjusted by an automorphism of the target to normalize translations: Sylow p-subgroups in the target's automorphism group are conjugate and p occurs only once in p!. The normalizer of translations is the affine group. Thus the shift orbits are exactly the unlabelled vertex-transitive tournaments.

Let e divide m. A sign class is fixed by shifting e precisely when a_(i+e)=ε a_i for a single ε∈{±1}; after m/e advances the antiperiodicity requires ε^(m/e)=−1. Thus the fixed count F(e) is 2^(e−1) when m/e is odd (choose e signs and identify global sign), and zero when m/e is even. The ordinary period must contain the entire dyadic part of m. Write m=2^ν q, q odd. For each s|q the number of **classes of tournaments**, not of words, of exact period 2^ν s is

    (1/(2^ν s)) Σ_(d|s) μ(s/d) 2^(2^ν d − 1).

All other periods vanish. This is just Möbius inversion of the fixed counts, after the sign twist has dealt with the even periods. In particular, if m is a power of two, every sign orbit has length m and there are 2^(m−1)/m classes. Examples:
```
p    periods with orbit counts
 7   1:1, 3:1
11   1:1, 5:3
13   2:1, 6:5
17   8:16
19   1:1, 3:1, 9:28
```

## Why this really is a modular-cover dictionary

On the open of X_0(p) where the quotient has no extra stabilizers, changing the generator of the cyclic subgroup gives the diamond action F_p^×/{±1} on X_1(p). See [Conrad's modular-curve construction](https://math.stanford.edu/~conrad/vigregroup/vigre03/moduli.pdf). Decorating a cyclic subgroup by a sign section of its nonzero elements, up to simultaneous sign, is exactly the associated finite cover there. An orbit of length d gives the intermediate diamond cover X_1(p)/H with |H|=m/d, restricted to that open; compactify by normalization. Since every period has the full dyadic part, every H is odd: the 2-Sylow of the diamond group acts freely on the decoration fiber for every odd prime. If m is a power of two all components are copies of X_1(p); at p=13 one instead has the degree-two intermediate cover and five copies of X_1(13). This is a covering decomposition, **not** a claim that the compact curves are isogenous to X_0(p) at arbitrary level or that a newform counts all tournaments.

## Recursive use without losing the old structure

The same module argument used at 11 works for every prime p. A regular tournament is regular on each module. Overlapping nonnested modules would split one of them into a nonempty directed ordinal sum, impossible by comparing the two average outdegrees. Translates of a module in a regular cyclic tournament are therefore equal or disjoint and their common size divides p. So each prime-order cyclic block above is indecomposable. When all are used as p-vertex replacements of base vertices, each fiber has no nontrivial directed cut; any module crossing fibers cannot overlap a fiber partially. The size-p modules are exactly the original fibers, and contracting them reverses the substitution. The period distribution is thus a verified palette grading for recursive blocks, not a classification of the ungraded prime cores. Compare the independent [rotating-triple link family](https://github.com/eliottcassidy2000/math/blob/6b725dfb4d10a9979243d9c9ccb2deb57b8a39b9/research/littlewood-a000568-ternary-link-primality.md) for other sizes.

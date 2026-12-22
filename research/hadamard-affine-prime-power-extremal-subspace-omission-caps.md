# Four affine directions over prime powers: sharp subspace omission caps and full extremizer dictionary

Gauss's prime-field residue obstruction forbids a capped clean double cover with omitted total p+2 and at least two omissions per class. [Euler's ternary quotient counterfamily](https://github.com/eliottcassidy2000/math/blob/bc4af668d2d793dac553be6cd2cf334c7287a95f/research/euler-affine-nonprime-four-direction-quotient-counterfamily.md) shows why it cannot simply be extended to prime powers. Here is a sharp all-field construction and classification at a fixed subspace shore.

Let F=F_q, q=p^e, and normalize four directions x, y, y-x, y-lambda*x, lambda not 0 or1. Let H be an additive subgroup stable under multiplication by lambda; equivalently it is a vector subspace over F_p(lambda). Write h=|H|, V=F/H, o=ord(lambda), N=(|V|-1)/o. Multiplication by lambda acts on V and each nonzero orbit has size exactly o: for k with lambda^k!=1 the scalar lambda^k-1 is invertible and preserves H.

**Theorem.** If A=B=H are the omitted label sets for the vertical and horizontal directions, the maximum possible total omitted count with nonempty C,D and no triple concurrence is q+h, whenever N>=2. Every equality configuration is of the form

    C = inverse image of a nonempty proper union of lambda-orbits in V minus {0},
    D = inverse image of the complementary union.

Thus the full labeled equality fiber has cardinality 2^N-2. Each C,D has at least h labels. In particular if h>=2 and N>=2, the hypothetical capped clean obstruction fails, with even the larger total q+h omissions. The selected lines form a double cover of size 3q-h, with max per-direction selected count q-h. No online improvement is claimed just from this static existence.

## Proof and sharpness

The four triple constraints for omitted label sets are

    C avoids B-A,
    D avoids B-lambda*A,
    D avoids C+(1-lambda)*A,
    D avoids lambda*C+(1-lambda)*B.

These follow by solving the three line equations. Substituting A=B=H and using invariance yields
    C,D subset F minus H,
    D disjoint C+H,
    D disjoint lambda*C+H.
In particular C,D disjoint and |C|+|D|<=q-h. More generally, on any omitted line of any one class, all omitted lines from the other classes intersect it in distinct points, hence total omissions <=q+minimum omitted class size. Our proposed equality reaches this geometric upper bound because the minimum class size is h.

If equality holds, C,D partition F minus H. The first joint disjointness then forces each H-coset meeting C to lie completely in C, so both are unions of entire cosets. The second forces lambda*C=C (multiplication is a permutation of these cosets). Thus the classification is necessary. Conversely any such invariant partition satisfies all four triple constraints immediately.

For h>=2, q+h>=q+2 and all omitted counts>=2; deleting some omitted labels preserves the no-triples property, so q+2 total with each >=2 is also attainable. (There is sufficient slack: four sets have at least 2 each, and q+2>=8 in our examples.) The static clean cover therefore cannot be excluded by the prime-field residue obstruction. Chronological one-erasure cost may still be high; that requires a strategy or a separate adversary.

## Uniform characteristic families

For every odd p>=5, every e>=2, choose lambda=-1 and H any codimension-one F_p-subspace. Then h=q/p>=p and N=(p-1)/2>=2. The simplest orbit union is one +/- pair; D contains all other pairs. Selected size =3q-q/p, and the marked equality fiber is 2^((p-1)/2)-2.

For p=3, e>=3, choose a codimension-two F_3-subspace H and lambda=-1; then h=q/9>=3, N=4, and there are 14 ordered C,D equality configurations. This gives Euler's total q+h but now all equality configurations with A=B=H. For other slopes, the same criterion applies with field of definition F_p(lambda), giving the exact cyclic-order restriction. The lambda orbits need not be quadratic cosets, only actual additive-quotient permutations.

## Independent literal replay

Direct point incidence, using digitwise addition in F_p^e for prime-subfield slopes, checked:
- q25,h5,lambda=-1: omitted counts (5,5,10,10), point omission histogram (200,100,325,0,0);
- q49,h7,lambda=-1: (7,7,14,28), histogram (686,686,1029,0,0);
- q49,h7,lambda=2 of order3: (7,7,21,21), histogram (735,588,1078,0,0);
- q27,h3,lambda=-1: (3,3,6,18), histogram (180,288,261,0,0);
- q81,h9,lambda=-1: (9,9,18,54), histogram (1620,2592,2349,0,0).
All 12,717 literal points checked; none has three omitted incident lines. Counts for the equality fiber follow analytically from the multiplier orbits. A separate exhaustive q9 normalized additive plane check for lambda=-1 found maximum 8 omissions with all sizes>=2; that small order is not covered by the h>=2 and N>=2 construction.

## Three fresh archived mechanisms

- [June CJJ subspace-vs-coset dichotomy](https://github.com/eliottcassidy2000/math/commit/5fd1f226627539207eefc4b2d0296280f06502b5) suggests treating the subgroup and its arithmetic cosets as distinct observables. Here the maximum forces literal coset saturation, not a numerical norm bound.
- [March Vitali–Fibonacci multiplier orbits](https://github.com/eliottcassidy2000/math/commit/59b8f0b131550f97a7146d299f023ccad10ac91e) supplies the orbit perspective: the equality fiber consists of entire multiplier cycles in a finite quotient.
- [Cyclic Nim energy and row-additive quotient of chess scans](https://github.com/eliottcassidy2000/math/commit/36684595149cde52ec236aea2d99597a3855022e) keeps a common additive image under all physical reads; similarly a single quotient must be used in each of our four directions.

This separates the prime-field residue obstruction from prime-power clean incidence geometry. It does not assert that the online-erasure optimum actually improves, nor that any prime-theoretic conjecture is proved.

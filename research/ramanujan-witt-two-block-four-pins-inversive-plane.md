# The two-block four-dimensional Hasse fiber sees the finite inversive plane

The [periodic Hasse norm-distance proof](https://github.com/eliottcassidy2000/math/blob/e9a9663b4af21831126f087170b3e08b71c44c7c/research/witt-periodic-hasse-fiber-norm-distance-and-root-pins.md) gives three arbitrary pins in its first four-dimensional two-block example. Here is the exact classification of **which fourth pins fail**, together with all four generalized Hamming weights. Work over K=F_(Q²), with subfield F=F_Q, and use the space
     
    a+b x+c x^Q+d x^(Q+1),  a,b,c,d in K.
     
For binary characteristic this is the exact t=2, r=1 periodic root-digit fiber, with Q a power of two. Over other characteristics the same four-dimensional subcode retains the same geometry. Append an algebraic infinity mark recording d. This completion is a code comparison, not an additional root in the original local calculation.

## Four pins: cross ratio, not just count

On P¹(K), write each section as
     
    a V^(Q+1)+b U V^Q+c U^Q V+d U^(Q+1).
     
Changing projective coordinates by an invertible linear substitution acts invertibly on these four sections, since it acts on the two two-dimensional factors related by Frobenius. Changing the representatives of points scales their rows by nonzero factors. This preserves rank tests on named pins (with the same changes to reported values). Normalize any distinct triple to ∞,0,1. Their evaluation rows are independent, and the one-dimensional kernel is a scalar multiple of x^Q−x. Thus a fourth row is dependent **iff the normalized coordinate lies in F**. On the original ordered quadruple, this is the subfield cross-ratio test. It does not depend on which three marks are used, as the anharmonic transformations preserve F.

Consequently each triple has one full dependent block of size Q+1, the inverse projective image of P¹(F). These are the [classical finite inversive circles](https://cpb-us-w2.wpmucdn.com/sites.udel.edu/dist/a/6387/files/2017/08/EbertXiang_4class-1xzww3c.pdf). On the affine chart they are exactly the norm circles N(x−z)=e for z∈K,e∈F* and the affine F-lines after adjoining infinity; the polynomials defining either have the required four-term support. Each such set including its infinity mark if needed has Q+1 points, and its already unique triple block must be the full set. The counts Q²(Q−1) and Q(Q+1) sum to Q³+Q, the triple-count number of blocks.

For Q≥3 the completed code's dual minimum weight is four: every triple is independent, and a circle supplies a dependent quadruple. In the affine chart the number of failing four-sets is
     
    Q²(Q−1) binomial(Q+1,4) + Q(Q+1) binomial(Q,4).
     
Every such four-set has rank three, so feasible four-mark data have precisely one linear relation and one coefficient degree of freedom. All other four-sets are invertible. No set is counted twice, by unique triple completion. At Q=2 there are no bad four-sets; the affine code is the full four-coordinate space. Direct finite-field norm and line enumeration for Q=3,5,7 gave respectively 18,1650,22540 failed four-sets and no duplicates.

## Full generalized weight hierarchy

In the completed code of length n=Q²+1, the maximum common zero counts for subspaces of dimensions 1,2,3,4 are **Q+1,2,1,0**. For a one-dimensional space this is the circle bound (any three zeros determine the section). For dimensions 2 and 3 no larger zero set is possible by independence of any three or two respective reads; the kernels of any two or one chosen evaluations attain equality. The full space has no common zero. Thus the generalized weights are **n−Q−1, n−2, n−1, n**. For the affine code the same formula uses n=Q², since a norm circle avoids infinity and two or one prescribed finite zeros remain available. Every minimum-weight section comes from a single circle, up to scale; in the affine code only norm circles attain the first weight. In particular the norm construction using concentric fibers is not a list of all extremizers: translating the center allows every norm circle.

The [Hasse pinning archive](https://github.com/eliottcassidy2000/math/blob/d026684ac3c76e0741badf43eab9a552a0945819/research/witt-joint-hasse-fiber-root-pin-and-norm-distance.md) passes from polynomial differences to actual next root digits at fixed labels; local nonzero row weights do not change this rank or support classification. This gives a literal finite projective-circle interpretation of one marked lift fiber. It does not identify the complex sphere with the residue field, or connect local fibers by a global shtuka comparison.

AI-assisted research.

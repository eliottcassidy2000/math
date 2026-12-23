# 065: Third and fourth switch moments detect six-vertex Pfaffians and named Gram cycles

Scope: [000065-pke-from-planted-xor](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000065-pke-from-planted-xor) is cryptographic; manifest only inspected. Independent tournament harmonic analysis extending [047–050](https://github.com/eliottcassidy2000/math/commit/4225ef6921d6124cead6144eea630b28e50d797c).

Let G=A^TA, Q=G−(n−1)I, and C cyclic triangle count after uniform cut switch. Centered Y=C−EC=−(1/4)Σ_{i<j} Q_ij s_i s_j. Then
E Y³=−tr(Q³)/64.
The fourth centered moment is
E Y⁴=3 Var(C)^2 − (1/128)Σ_edges Q_ij^4 + (3/32)Σ_4cycles ∏_{e∈cycle} Q_e,
where the last sum is over distinct unoriented simple 4-cycles (not induced cycles).

## Proof by actual boundary
A product of named pair characters has nonzero expectation iff their edge multiset has even degree at every vertex. For third moment this forces three different edges making a triangle; there are 3! orderings, and tr(Q³) is six times the sum of triangle products. For the fourth moment the possible even multisets are a single edge four times; two distinct edges each twice (6 orderings); or a simple 4-cycle with four distinct edges (24 orderings). Substitution and expansion of variance squared gives the stated formula. This generalizes the peer's affine direction cubic moment (triangles are dependencies of pair labels), without demanding independent edge characters.

## Six-vertex Pfaffian interpretation
Let e_4,e_6 be the corresponding coefficients of det(xI−A), i.e. sums of squared Pfaffians of induced 4- and 6-subsets. Put p1=tr G/2=n(n−1)/2. Newton identities on the positive squared-singular values of A, each counted once, give tr G³=6e6+2p1³−6p1 e4. Also tr Q³=tr G³−3(n−1)tr G²+2n(n−1)³. From 049, e4=C(n,4)+8K. Therefore at fixed n and fixed conference-four count K, the third central moment is an affine readout of the entire six-minor aggregate e6, slope −3/32. The variance only read the 4-set diamond count; this next harmonic statistic reads a genuinely higher-dimensional simplex quantity. No claim that e6 is determined by K.

Fourth cumulant also has an explicit matrix form:
E Y⁴−3 Var²=[3 tr(Q⁴)+4Σ_edges Q_e⁴−6Σ_i(Σ_j Q_ij²)²]/256.
This follows by partitioning closed walks of length4 in tr(Q⁴) into repeated edges, two-edge wedges, and simple 4-cycles. The last two terms distinguish spectral trace from named local moments, so even the first four spectral moments do not in general determine the whole switch distribution.

## Extremal classes through n10
Exact switch enumeration at the known maximum-diamond representatives (root keys from 050,051):
| key | third central moment | fourth central moment |
|---|---:|---:|
| 600626 | -2.625 | 67.59375 |
| 1193058 | -2.625 | 79.59375 |
| 8541282 | -2.625 | 79.59375 |
| 8795234 | 3.375 | 76.59375 |
| 10893457 | 9.375 | 82.59375 |
| 2725550405 | 15 | 117.5 |
| 2734197286 | 0 | 57.5 |
At n9 the two six-magnitude3 Gram classes have μ3=27/8 and 75/8. Three classes share μ3=−21/8 despite distinct Gram fingerprints, but the fourth moment separates the compressed one-edge class from its converse-paired companions. Thus variance, third, fourth jointly distinguish all four possibilities modulo converse in the extremal n9 census. At n10, both optimal classes have variance5; the conference deletion has μ3=15, pentagon has μ3=0. The latter has a perfectly symmetric triangle-count distribution. This exact distinction follows also from the Gram spectra in 052.

## Dictionary
The recent projective triple-moment detector, the older 4-vertex tilings and 6-vertex tournament threshold, and the 8-copy Gilbreath named overlap all meet in a boundary character computation. Here each new order reads actual simple cycle or Pfaffian incidence, not just a scalar score. This is independent finite graph harmonic analysis and not a cryptographic claim or an unrestricted proof of the maximum-diamond conjecture.

**Exact cospectral witness.** For keys600626,1193058,8541282, the four power traces of G are identically (72,744,8808,115656). Since at n9 G has one zero and four paired positive eigenvalues, these four traces determine its entire spectrum by Newton identities. Nevertheless fourth moments 67.59375 and 79.59375 differ. Thus even FULL Gram spectrum does not determine switch triangle distribution.

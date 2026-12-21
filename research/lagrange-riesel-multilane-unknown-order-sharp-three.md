# Cross-order stability for any fixed number of linked lanes

Extend [Weil's same-order multi-lane theorem](https://github.com/eliottcassidy2000/math/blob/43dd513d3b3c8a96848d077f02942ea2e9273417/research/weil-riesel-multilane-linked-spectrum-sharp-sixth-margin.md) using the [coupled two-lane determinant](https://github.com/eliottcassidy2000/abstract-structures/blob/99b1adcf4d91c69d99698967d50391c53fe54301/abstract-concepts/shared-determinant-rounding-for-linked-torus-reads.md). For fixed d≥2, use d linked frequencies 1,…,d, each summing the d cosines (arbitrary primitive base frequency absorbed into the lane exponents). Assume all lanes are units and distinct up to sign. For both clock orders at most N, distinct folded angle records have separation **Ω_d(N^−2d)** in max norm. For d=3 this exponent is sharp even if the orders are required to differ.

## Simultaneous rounding rather than multiplying separate uncertainties

Write the folded fractions as x_i=a_i/n sorted in (0,1/2); analogously X_i=A_i/m. Newton identities and the triangular Chebyshev change of basis recover the monic polynomial of d cosine values. Coefficient discrepancies are O_d(ε) when all linked reads differ by at most ε. Within either record each pair of cosine values is separated by c N^−2 (fractions have common denominator and stay ≥1/(2N) from endpoints). Around each first cosine root take a radius c' N^−2, choosing c' sufficiently small compared with c. The intervals are disjoint, and at their endpoints the first polynomial has magnitude at least c_d N^−2d with opposite signs. If ε is below a sufficiently small constant times N^−2d, each interval traps one root of the second polynomial. Consequently, in sorted correspondence, evaluating the first polynomial at the second root gives
```
 |cos(2πX_i)−cos(2πx_i)| ≤ C_d ε / prod_(l≠i) G_il,
 G_il = |cos(2πx_i)−cos(2πx_l)|.
```
Every nonmatched factor in the product at the evaluated point is comparable to its first-record value by the choice of radius.

If any pair of first fractions is separated by at least 1/4, the corresponding cosine gap is bounded below absolutely. For either member the bound above is O_d(ε N^(2d−4)), too small for any distinct reduced fraction with denominator at most N, since a distinct one differs by ≥c N^−3 in cosine. One matched root determines the common denominator n=m. In this case every remaining match is also exact: the trapping interval is smaller than the separation for a single clock.

Otherwise the angular diameter is below 1/4. Reflect both records about 1/4, reversing their orders if necessary, to make x_i≤3/8 for all i (choose the endpoint closer to the midpoint of the extreme fractions). This changes the sign of odd linked reads but preserves all discrepancies. The allowed numerators are now integers or half integers. For any i≠j put x=x_i<y=x_j and X=X_i,Y=X_j. Use the individual bound with the factor G_ij retained, and the other d−2 factors bounded below by cN^−2. The product-of-sines identity gives
```
 |a_i A_j−a_j A_i|
   = nm |xY−yX|
   ≤ C_d nm ε N^(2d−4) (x/y+y/x)/[(y−x)(x+y)]
   ≤ C'_d ε N^(2d).
```
In the last step x≥1/(2n), y−x≥1/n. Since the determinant lies in (1/4)Z, all determinants vanish for sufficiently small ε. The two whole angle records are then proportional. Their coordinate shifts have the same sign, so if they are not identical even the first linked sum differs by at least cN^−3. This rules out ε below the claimed scale.

## A genuinely cross-order sixth-power tie

Use the lane triple (1,2,3) at n=P and (1,18,19) at m=7P for primes P>19. All six lanes are primitive at their respective orders. At common scale 7P the triples are (7,14,21) and (1,18,19). Their sums of squares and fourth powers are identically 686 and 235298, while their sixth-power sums differ by 12355200. So Taylor expansion of each of frequencies 1,2,3 gives O(P^−6) difference (indeed the coefficient at the sixth is nonzero).

There is a triangular explanation for that tie. Any triple (a,b,a+b) has fourth-power sum equal to half the square of its square-sum, so the two equations reduce to a single norm a²+ab+b². The pairs (7,14) and (1,18) both give 343=7³. The sixth sum retains the product term and separates them. Unlike a same-order tie this example uses different primitive denominators, even though the arithmetic comparison puts both on one common grid. It proves the sharp three-lane exponent, not sharpness for every higher d and not an arithmetic Riesel covering.

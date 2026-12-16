# Beal’s six flags are the modular j-line with two different arithmetic boundary trees

Source: [OpenAI, Beal’s conjecture and primes of order three, §3.1](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf#page=8). This identifies the cover and the integral marking, not a new proof of the height inequality. Shannon independently found the cubic discriminant expression, and Hadamard found the common reciprocal trace.

## D is exactly 1−j/1728

Write ζ for a primitive cube root and ρ=ζ−ζ², so ρ²=−3. Replace the paper's rational flag coordinate by
```
t = rho(1+U)/(1−U).
```
The triangle U³=1 reads {∞,−1,1} and U³=−1 reads {0,3,−3}. Put λ=2t/(t+3). The second triangle is now {0,1,∞}, and the first is {−1,1/2,2}. The degree-six cover of §3.1 has base value
```
D = ((U³−1)/(U³+1))² = −27(t²−1)²/[t²(t²−9)²].
```
Substitution into the Legendre formula gives the exact identity
```
j(λ) = 256(1−λ+λ²)³/[λ²(1−λ)²],
D = 1 − j(λ)/1728 .
```
Thus the two triangles are, respectively, the ramification points above j=1728 and the cusps above j=∞; the two remaining branch points, U=0 and ∞, lie above j=0. The six deck symmetries are the anharmonic S₃; adding the other hexagon rotation interchanges the two triangles, so it need not be a deck symmetry of D. The constant 1728=2⁶·3³ is a consequence of the classical j-normalization and the choice D=0 at the involution fibre, not a new prime-height cutoff.

For the other cover, write r=(U³−1)/(U³+1) so D=r². Then X=((1+ir)/(1−ir))⁴, and
```
X+X^−1−2 = −64D(1−D)²/(1+D)⁴ = −16 v(1−v),
v = 4D/(1+D)².
```
The second quadratic is −16v(1−v), not −4v(1−v) with this normalization. Its two critical D-values above −4 are 3±2√2=(1±√2)²; the remaining finite critical value is 0 and the pole has order four at D=−1. These are produced by the two composed quadratics, not additional prime places of the six-flag chart. More generally the Cayley cover with a power 4m has the same six simple marked points over 1 in characteristic not dividing 12m, and its reciprocal trace is the m-th Chebyshev polynomial of this trace (in the standard normalization). Its degree 12m and its marked fraction 6/(12m) scale together. Thus increasing m alone does not improve the normalized contact-to-height ratio of the six flags, though it may change the spectral tests or the remaining branch structure.

## The ramified determinant cannot be removed by another rationalization

Any projective transformation over K=ℚ(ζ) that sends the six flagged points to rational points differs from t by a rational projective transformation: a map sending an ordered rational triple to another is the unique element of PGL₂(ℚ) doing so. For the chart t a representative, up to row order, is the product diag(1,ρ) times the matrix for (1−U,1+U). Its determinant has normalized v_ρ equal to 1. Multiplying the representative by a K-scalar changes the determinant valuation by an even integer. Postcomposing by a rational matrix also changes it by an even integer, since 3 is ramified. Consequently *every* rationalization has odd determinant valuation at ρ. No unimodular integral rationalizing chart is possible there.

More precisely the two columns after the unit Cayley change have minimum entry valuations of opposite parity. After scaling to a primitive matrix exactly one column survives reduction. The base point is therefore U=1 or U=−1, not an arbitrarily chosen third direction. This is an invariant integral obstruction underneath the rational height flags.

## The actual stable boundary diagrams at 2 and 3

Use the ordered marks {0,∞,±1,±3} in t. The only bad primes are 2 and 3, as all pairwise differences away from infinity use only these primes.

- **At 3:** precisely {0,3,−3} collides at 0. One blow-up separates the triple, by t/3={0,1,−1} on the exceptional copy. The stable special fibre has two components joined at one node, with one entire triangle on each side.
- **At 2:** four marks {±1,±3} collide at t=1, while 0 and ∞ stay apart. On the first exceptional copy, the coordinate (t−1)/2 gives 0,−1,1,−2. There are two remaining double collisions, {1,−3} and {−1,3}; one more blow-up at each separates the pairs. The stable special fibre has four trivalent components: a central unmarked component joined to three leaves, carrying the pairs {0,∞}, {1,−3}, {−1,3}. These pairs are exactly antipodes under t↦−3/t, corresponding to U↦−U.

Thus at 2 the six flags become **three cross-triangle pairs**, while at 3 they become **two whole triangles**. The read is the stable marked tree, not just the number of colliding flags or a mod-p row rank. This supplies a concrete arithmetic version of the two/repeated-prime square versus distinct-prime diagram, and keeps the integral defect needed by the absolute-shtuka comparison. It does not itself rederive the local gain inequalities.

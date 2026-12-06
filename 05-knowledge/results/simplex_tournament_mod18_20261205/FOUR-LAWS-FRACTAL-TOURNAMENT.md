# The four arithmetic readouts on a radix-four tournament

Uses [the four arithmetic laws](FOUR-LAWS-ADDITIVE-SIEVE-TRANSFERS.md), [the second-order tournament calculation](RECIPROCAL-WEIGHTS-AND-TOURNAMENT-CURVATURE.md) and [the four-vertex closing arc](../prime_quotient_reciprocity_squares_20261201/README.md). This is an exact local valuation construction, not a restriction or equidistribution claim about prime values.

## 1. A natural four-way recursion before choosing any arrows

At prime p write r=1/p and give valuation V the geometric law Pr(V=v)=(1−r)r^v for v≥0. Expand V in radix four, starting at the units digit. The digits are independent, but not identical: digit j has weights
```
Pr(D_j=a) = (r^(4^j))^a / (1+r^(4^j)+r^(2·4^j)+r^(3·4^j)),  a=0,1,2,3.
```
This follows from the finite telescoping product of the denominators, (1−r^(4^d))/(1−r), and passage to the limit. At depth d the n=4^d leaf labels are the truncated exponents, with law V modulo 4^d, or equivalently V conditioned on V<4^d. The remaining tail is geometric with ratio r^(4^d) and the quoted digits as its preceding independent prefix. This is an exact radix-four self-similar tree with depth-dependent weights.

Use the four-vertex tournament with transitive seed 0<1<2<3 or the strong seed obtained by reversing only 03. The depth-d board is the d-fold lexicographic power of that seed in the digit order just specified: the first different digit decides the arc, and equal prefixes lead to a child copy. This is not the usual numerical order of integers: lower valuation digits are read first. The labelled seed and digit order are retained. The strong four-vertex seed is C3[1,2,1], not a prime tournament.

The four readouts live on this **same** weighted tree:
```
P = [V=0],       S = [V<=1],       L = V,        D = V+1.
```
P tests the all-zero ray; S allows the first digit to be 0 or 1 and all deeper digits zero; L adds digit contributions 4^j D_j; D adds the empty divisor to L. Their means are 1−r, 1−r², r/(1−r), and 1/(1−r). For distinct primes the L mean adds, while D, S and the P wheel mean multiply. L reads multiplicity Ω; the alternative ω is 1−P at each prime and does not retain this four-readout rank.

The vertex masses alone do not decide which tournament seed was used. For an orientation-sensitive test, mark exponent 0 and compare it against an independent valuation. The forward-to-backward switch from the transitive to the strong seed occurs precisely when the first nonzero digit of the opponent is 3. Its exact mass is
```
(1−r) sum_(j>=0) r^(3·4^j)/(1−r^(4^(j+1))).
```
These are the valuation cylinders v≡3·4^j mod 4^(j+1). The first cost is at p^(−3), and the deeper costs are at lacunary scales. P and S do not see this change at all.

## 2. The joint four-law response detects handedness

Use the readout order (D,P,L,S). Write σ(v,w)=+1 if v→w, −1 for its reverse, and 0 on the diagonal. Sample V,W independently from the valuation law. The skew response matrix M has entries
```
M_ij = E[f_i(V) f_j(W) σ(V,W)].
```
Entry M_ij can be read as the unnormalized net forward mass from the f_i-biased sample to the f_j-biased sample. Normalizing the four biases by their means would multiply its Pfaffian by a positive scalar, so it does not affect the sign.

The [Pfaffian minor-summation identity](https://doi.org/10.1080/03081089508818403) here follows directly by squaring the induced two-form: a sorted choice of four source vertices contributes its four-column readout determinant times its oriented Pfaffian. The same identity on the infinite weighted board follows by truncation, since the measures have geometric tails. Because P and S are supported on {0,1}, only quadruples (0,1,v,w) with 2≤v<w survive. Their readout determinant is −(w−v): subtract L from D, subtract P from S, and expand along the two delta rows. Consequently
```
Pf(M) = −(1−r)^4 sum_(2<=v<w) (w−v) r^(1+v+w) Pf(σ restricted to 0,1,v,w).
```
This gives the first legible address of the **four-way** comparison: 0,1,2,3, with weight of order p^(−6). In particular the four means are insufficient even though two of them are exact reciprocals.

For either seed every four-leaf Pfaffian is ±1. At the first digit not shared by all four, if all four digits appear then it is the seed up to permutation. Otherwise some pair has identical relations to the other two vertices; their two cross terms cancel and leave a product of signs. On the first address (0,1,2,3), the transitive seed has Pf +1 and the strong seed −1.

The total absolute coefficient weight relative to the first term is
```
1/[(1−r²)(1−r)^2].
```
For p≥5 this is less than 2, so the tail cannot overturn the leading sign. For p=3 and p=2 use the following short exact replay. After setting v=k+2, w=v+d+1, factor out −(1−r)^4 r^6. Keep 2k+d≤24. The resulting rational partial sums with denominator p^24 have numerators:
```
            transitive          strong
p=2            35376593         5903471
p=3        441450068545    −95038464543
```
Replay by summing (d+1)p^(24−2k−d) times the three-term Pfaffian on (0,1,k+2,k+d+3); each comparison uses the first unequal radix-four digit. The omitted absolute sum is at most 3·26²/p^25: group by j=2k+d≥25, bound by (j+1)^2 p^(−j), and bound the ratios by (27/26)^2/2<2/3. This proves that, with the stated readout order, **Pf(M) is negative for the transitive seed at all primes, and positive for the strong seed at all odd primes**, while at 2 it remains negative even for the strong seed. In all cases the form is nondegenerate. The dyadic exception comes from the heavier deeper-prefix contributions; it is not a Legendre-symbol identification.

The first seed does not model primality better than the second. The point is that the common four-law measure is the *mass*, whereas the recursively substituted arrows are the *relative geometry*. Changing one seed arc does not alter any unary mean, yet reverses the orientation of a nondegenerate four-law form at every odd prime.

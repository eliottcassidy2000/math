# A squared Krawtchouk minorant improves the full-splitting cover barrier

**Proved using Hadamard's uniform splitting-intersection estimate.** In the [common moment-curve model for Erdős #1192](https://github.com/eliottcassidy2000/math/commit/c7fb8473d272e5a6ff4a44a42b5c16db4426b610), for fixed r≥4 put δ=1/r!, q=1−δ, and H(x)=−x log x−(1−x)log(1−x). A cover needs at least
```
(log p)/(2D_r) − O_r(sqrt(log p log log p)) translations,
D_r = 2H(δ)+2δ log((1+δ)/q)+log q.
```
For r=4 the leading constant is 1.6087554, improving the 1.014 obtained with a Bonferroni truncation. As r grows the constant is asymptotic to r!/[4 log(r!)]. This is a lower bound for translations of a single common moment-curve sumset, not a resolution of the general basis problem.

## 1. Shape the minorant against the actual independence model

Let X_i∈{0,1} indicate membership in translate i, for i=1,...,m; the uncovered event is all zeros. For the comparison product law the X_i are iid Bernoulli(δ). Put
```
d = floor(δ m + 3 sqrt(m log m)),
K = sum_(i≤d) binom(m,i) (δ/q)^i,
Q(X) = (1/K) sum_(|I|≤d) product_(j∈I) (δ−X_j)/q,
P(X) = (1−sum X_i) Q(X)^2.
```
For large m, d<m/2. At all zeros Q=1 and P=1; elsewhere P≤0. Thus P is a pointwise minorant of the uncovered indicator. The terms of Q are mutually orthogonal for the comparison law, and their squared norms before division by K are (δ/q)^|I|. Hence
```
E Q² = 1/K = q^m / Pr(Bin(m,δ)≤d).
```
The binomial upper tail ε_m=Pr(Bin(m,δ)>d) is O(m^(-10)), e.g. by the exponential-moment bound E exp(t(X−δ))≤exp(t²/8) and optimization in t. Since Q(0)=1,
```
E P ≥ q^m − m (E Q²−q^m)
    = q^m (1−m ε_m/(1−ε_m)).
```
So the minorant already keeps essentially the entire independent uncovered density while having degree only 2δm+O(sqrt(m log m)), instead of about 4δm.

## 2. Charge the actual coefficients, not a count of possible tests

Read all polynomials in the squarefree intersection basis, using X_i²=X_i, and write ||·||_1 for the sum of absolute coefficients. This norm is submultiplicative because reduction simply collects coefficients. Put B=(1+δ)/q. Then
```
||P||_1 ≤ (1+m) ||Q||_1²,
||Q||_1 ≤ K^(-1) sum_(i≤d) binom(m,i) B^i.
```
Since H(x)+x log B is increasing near and below δ,
```
log ||P||_1 ≤ 2m[H(δ)+δ log B+log q] + O_r(sqrt(m log m)).
```
These bounds do not rely on cancellation among coefficients after squaring.

Hadamard's intersection estimate, after dividing by p^r, bounds the difference from the comparison moment δ^j by O_r(j/sqrt(p)+j²/p) uniformly for each individual subset of size j. Apply it to the coefficients of the squarefree P, of degree at most 2d+1. The aggregate error divided by q^m is
```
O_r((m²/sqrt(p)) exp(m D_r + O_r(sqrt(m log m)))).
```
This tends to zero for m equal to the claimed logarithmic threshold minus a large enough multiple of sqrt(log p log log p), so a positive uncovered proportion remains. Every shorter menu can be extended to that size by distinct shifts, and hence cannot cover either.

The same idea is a moment-curve instance of the tournament energy readout: use low-degree modes to synthesize a localized witness, square it for sign control, and pay coefficient mass only in the basis the intersection estimates actually see. This proof uses the existing uniform all-splitting estimate rather than assuming independent translates.

## 3. Keeping overlaps improves the quartic coefficient to 1.61014

The 1.609 threshold also appears in [Hadamard's independently obtained projection argument](https://github.com/eliottcassidy2000/math/commit/028a1480d7b91c2925cdc728b9cb39ff9e82273e). Its triangle bound can be sharpened *inside* the square, before forming the coefficient sum:
```
||(δ−X)^2/q²||_1 = [δ²+(1−2δ)]/q² = 1,
```
whereas multiplying the one-factor norms gives B². In the term associated with subsets I,J, therefore, the sharp product bound is B^(|I△J|). For fixed |I|=i and uniformly chosen |J|=j put γ=1−B^(-2). Then
```
E[B^(−2|I∩J|)] ≤ (1−γ i/m)^j.
```
Indeed this is the degree-j elementary symmetric mean of a list of i entries B^(-2) and m−i entries 1; it is at most the j-th power of the arithmetic mean. Consequently
```
||P||_1 ≤ (1+m) K^(-2) sum_(i,j≤d)
 binom(m,i) binom(m,j) B^(i+j) (1−γ i/m)^j .
```
The exponent in the summand is at most m times H(x)+H(y)+(x+y)log B+y log(1−γx), for x=i/m and y=j/m. It increases in both variables on the relevant box [0,d/m]^2, for large m: d/m<1/10 and the derivatives of H exceed log 9 there, whereas the negative correction derivatives have magnitude at most 1/9. Use x=y=d/m. In the main theorem we can now replace D_r by
```
D_r^overlap = D_r + δ log(1−δ(1−B^(-2))).
```
The same error holds. At r=4 the reciprocal coefficient 1/(2 D_r^overlap) is 1.61014135. The gain comes from using the Boolean idempotent relation at the shared coordinate; disjoint tests keep the old norm, so no blanket coefficient discount is valid.

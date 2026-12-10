# The optimal real MRB support at every fixed period

**Result.** Among all nonzero real mean-zero periodic twists of given exact period q≥2, the smallest ratio of all-height to per-unit log-cubic rarity is attained by the single real Fourier pair {1,−1} (one residue if q=2). It has a finite formula. Partition the positive integers coprime to q into classes by
```
m ∼ n  iff  m² ≡ ±n² mod q.
```
Let ℓ_C be the least positive integer of class C and let P(q)=∏_(p∤q)(1−p^(−2)). The optimal ratio is
```
1 − P(q) Σ_C ℓ_C^(−2).
```
In particular it is O(q^(-1/2)) for *every* q. For primes the split and nonsplit cases have different scales:
```
q=p≡3 mod 4:   ratio ∼ 12/(π² p);
q=p≡1 mod 4:   ratio = (6/π²)(log p)/p + O(1/p).
```
All statements refer to log-cubic exponents of the limiting field. The optimal ratio is not an optimal absolute rarity exponent. For the equal-amplitude pair attaining the ratio, the absolute all-height exponent grows on the prime subsequences; see below.

This optimizes the [squarefree pivot formula](https://github.com/eliottcassidy2000/math/commit/24e4a86fe6704d45aba5838efc041d180c25b31e) and strengthens [Euler's unit-support saving](https://app.slack.com/archives/C0CR5PHT4LR/p1796924884019779) by selecting just one real Fourier pair.

## 1. Why a single pair wins, including against nonunit supports

For a sign orbit {a,−a} of residues modulo q, write g=gcd(a,q) and Q=q/g. The active indices are g n' with n'≡±a/g mod Q. Multiplication by g induces a bijection on squarefree kernels (toggle the prime factors of the squarefree kernel of g), and preserves ordering within a kernel. Thus the active-index density and pivot density both scale by 1/g from the reduced support, with no change in their ratio.

On reduction to Q, the pair is a unit pair. Let H_Q be the image of squaring in (Z/Q)^×/{±1}. The represented residues of squarefree kernels are exactly the sign-orbits in a coset of H_Q, and the least square multiplier for each is the least positive representative of the corresponding square-image class. A squarefree residue coprime to Q has density P(Q)/Q. Both the active count and the pivot count multiply by the size of a sign orbit (two unless Q=2), so the latter as a fraction of the former is
```
W(Q)=P(Q) Σ_(C mod signed squares) ℓ_C^(-2).
```
This is independent of the chosen reduced unit pair. For any union of sign orbits, the active densities add but the pivot density is at most the sum of their pivot densities: a squarefree kernel used by two orbits has a single first active index in their union. Thus the pivot fraction of any real support is at most max_(Q|q,Q≥2) W(Q).

To see that this maximum is W(q), identify W(Q) as the normalized sum of the largest weight per signed-square image among integers coprime to Q, with weight m^(-2) and total Z(Q)=1/P(Q). For Q|q, write such an integer as m=d n, where every prime factor of d divides q but not Q, and n is coprime to q. For a fixed d, its image simply translates the signed-square image of n modulo Q. Replacing the maximum over the union of d's by the sum of those maxima and dividing by Z(Q)=Z(q) Σ_d d^(-2) shows that W(Q) is at most the corresponding maximum-weight statistic for the integers coprime to q with the *Q* image. Refining the classes to the q signed-square image can only increase the statistic. Hence W(Q)≤W(q). The pair {±1} modulo q attains it and has exact period q.

The divisor inequality is strict if q has a prime not dividing Q: d=1 and a suitable positive power of that prime give two positive competing weights in the same image. With unchanged prime set it is equality exactly when no signed-square image class splits under the refined modulus. Among purely unit supports, any union of at most one sign orbit per coset of H_q also attains the optimum, and two sign orbits in the same coset make the inequality strict by positive-density pivot overlap.

## 2. The prime dichotomy

The optimal ratio is the normalized weight of positive integers that are not the least representative of their signed-square class. Distinct m,n below √(q/2) cannot collide, because both the nonzero difference of their squares and the sum of their squares have absolute value <q. This gives O(q^(-1/2)) by the convergent inverse-square tail, uniformly since P(q)≤1.

For p≡3 mod 4 the minus sign is impossible for unit squares, so the least representatives are exactly 1,…,(p−1)/2. The tail excluding multiples of p weighs 2/p+O(p^(-2)), and multiplying by P(p)=6/[π²(1−p^(−2))] gives the nonsplit estimate.

For p≡1 mod 4 choose i²≡−1 mod p. First fold by ordinary sign, leaving 1≤m≤(p−1)/2. Two distinct folded representatives pair up by the multiplication by i; the larger m is discarded. Thus extra discarded weights up to (p−1)/2 are exactly
```
Σ_(0<n<m≤(p−1)/2, p|m²+n²) m^(−2).
```
The two congruence lattices n≡±im mod p are Gaussian prime ideals of index p, rotations of √p Z². One can see this by choosing conjugate Gaussian prime factors of p; modding out by either sends the Gaussian unit to one of the two roots of −1. Their intersection is pZ², outside the open triangle in question. A square-cell boundary estimate in each rotated lattice gives the count up to m≤M as
```
N(M)=M²/p+O(M/√p+1).
```
There are no points for M<√(p/2). Partial summation up to p/2 now gives (log p)/p+O(1/p): the main integral is (2/p) log[(p/2)/√(p/2)], and both boundary and error terms are O(1/p). Adding the ordinary tail after p/2 changes only O(1/p). This proves the split estimate.

## 3. Small ratio need not mean small absolute rarity

For the pair ±1 the first index is 1 and all active Fourier magnitudes agree. Its edge is specified by
```
1 = B(v_*) = Σ_(n>1,n≡±1 mod q) n^(−3/4) exp(−v_*√(2π/q)(√n−1)).
```
Set v=t q^(−3/2). Writing n=qℓ±1 and comparing the decreasing sum in ℓ with its integral gives
```
B(t q^(−3/2)) → 4√π / (t√(2π))^(1/2).
```
Indeed, after the factor 2q^(−3/4) the integrand is ℓ^(−3/4) exp(−t√(2π)√ℓ/q^(3/2)); its integral equals 2√π times the inverse square root of the exponential parameter. Replacing qℓ±1 by qℓ has uniformly vanishing relative effect, and the endpoint error is O(q^(−3/4)). Monotonicity of B then gives v_*∼8√(2π) q^(−3/2). The per-unit log-cubic coefficient for two modes is 1/(6πv_*²)∼q³/(768π²).

Therefore along prime moduli the *absolute* all-height coefficient for this ratio-optimal pair is asymptotic to p²/(64π⁴) if p≡3 mod 4, and to p² log p/(128π⁴) if p≡1 mod 4. The disparity between vanishing ratios and growing absolute exponents comes from the moving edge, not from another pivot effect.

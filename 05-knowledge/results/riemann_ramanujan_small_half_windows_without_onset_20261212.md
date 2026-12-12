# Small Euler half-windows control the escaping radius, without onset

Let P(z)=∏(1−α_i z), with n≥2 and the multiset invariant under α↦1/conj(α). Put h=⌊n/2⌋, write a_j=[z^j]1/P, and suppose 1≤R=max|α_i|≤B. For M≥1 put ε=max_{0≤j<h}|a_{M+j}|. Then
```
R^M − R^(−M) ≤ C(n,B)(M+n)^(n−1) ε(1+ε).
```
In particular, for ε≤1, log R ≤ C'(n,B) ε^(1/(n−1)), **uniformly in the starting index M**. No angular separation, simple-root assumption, or waiting period is needed. The exponent is a guaranteed one, not an optimality claim. These are local coefficient tests, not automorphic estimates.

This takes [Littlewood's exact reflection](https://github.com/eliottcassidy2000/math/blob/150cf7be0a0939d770d43f8e0d45d30a18397a59/05-knowledge/results/littlewood_ramanujan_half_window_exact_no_onset_20261212.md) into the small nonzero regime. [Kaczynski's sharp-width late test](https://github.com/eliottcassidy2000/math/blob/9e3161b650d5271fc040b25d47f19b0a47ca32b3/05-knowledge/results/kaczynski_ramanujan_sharp_half_width_euler_growth_windows_20261212.md) has a stronger late normalized constant; the point here is a uniform estimate for early and intermediate windows too.

## 1. Reflect while keeping the block error

Set D=M+h, r=n−h−1, Q=Σ_{j<M} a_j z^j. The truncated identity gives
```
P Q = A + z^D T,  A=1+z^M E,  deg E<h,  deg T≤r.
```
Indeed E is the negative of the product of P with Σ_{j<h} a_{M+j} z^j truncated below h. Its coefficient ℓ¹ norm is at most C(n,B) ε. Work in the Laurent quotient by P; z is a unit since P(0)=1. Define the padded conjugate reversal T*(z)=z^r overline(T(1/conj z)), and denote f†(z)=overline(f(1/conj z)). Since P is reciprocal up to a scalar, reduction of the identity and of its conjugate reversal in degree D+r gives
```
z^D T = −A,      T* = −z^(D+r) A†,
TT* − z^r = z^r(z^M E + z^(−M) E† + EE†)     (mod P).
```

## 2. A quotient bound with no root-gap denominator

For any integer k, the degree <n representative of z^k has coefficient ℓ¹ norm ≤ C(n,B)(1+|k|)^(n−1)R^|k|. To see this for k≥0, Newton interpolate z^k at the n zeros w_i of P, counting multiplicities. The coefficient at basis element ∏_{i=1}^j(z−w_i) is the complete homogeneous polynomial of degree k−j in w_1,…,w_{j+1}, interpreted as zero for k<j. This identity follows by taking divided differences of the generating function 1/(1−tz): the j-th difference is t^j/∏_{i=1}^{j+1}(1−tw_i), including coincident nodes by polynomial continuity. For k≥j its magnitude is at most binom(k,j) R^(k−j), and the basis polynomial has norm ≤(1+B)^j. For negative k apply the same proof to y=1/z with roots 1/w_i, then replace the fixed powers y^0,…,y^(n−1) in the quotient by P. They have uniformly bounded representatives: if P=1+Σ_{j=1}^n p_j z^j, then y=−Σ_{j=1}^n p_j z^(j−1); products of bounded degree reduce with bounded coefficients because |p_n|=1. All |w_i| and |1/w_i| are at most R by reciprocal symmetry.

The left side of the reflected identity already has degree 2r<n. Reduce each monomial on the right, whose exponent has absolute value at most M+n. Its remainder has ℓ¹ norm at most
```
η = C(n,B)(M+n)^(n−1) R^M ε(1+ε).
```
On the unit circle TT*=z^r|T|², so |T|≤√(1+η) on the closed unit disk by the maximum modulus principle.

## 3. Recover the radial gap before any onset

At a zero w of P with |w|=1/R the original identity gives
```
R^D ≤ |T(w)| + R^h |E(w)| ≤ √(1+η) + C(n,B) ε R^h.
```
If L≤√(1+η)+x, with L,x≥0, then L²≤1+η+2Lx (square L−x when nonnegative; otherwise this is immediate). Apply this with L=R^D and x=CεR^h, then divide by R^M. Since R≤B and D=M+h, this proves the first bound. For the second, let x=M log R and use 2sinh x≥c_n x^(n−1) for all x≥0, with (M+n)/M≤n+1.

**Mechanism.** Reflect an approximately annihilating relation, remove its unknown high-degree quotient, and bound the carry back into the low-degree representative by confluent interpolation. The reflected relation produces a *squared* radius which absorbs the single power R^M that the carry costs. Turning that carry into a bound independent of M before using the squared radius would lose the conclusion.

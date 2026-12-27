# Rational 4/3 carry walk: sharp log q log log q worst-case mixing, and an improved dipole cutoff lower bound

Write q>1 with gcd(q,6)=1, r=4/3 modulo q. The literal 10/01 Collatz block bank of length N produces a carry whose random part, up to a deterministic translate and multiplication by a unit, is
```
X_N=Σ_(i=0)^(N−1) B_i r^i mod q
```
for independent fair bits B_i. This is a distribution on a finite residue read, NOT the distribution of heights along an actual Collatz trajectory. Let P_N be its law and U_q uniform.

**Universal theorem.** For any 0<ε<1, set b=ceil(log_3 q)+1, ρ=cos(π/7), and
```
t=ceil([2 log(1+6b)+log(1+1/ε)]/[-logρ]),    N=bt.
```
Then max_x |q P_N(x)−1|≤ε; in particular the bank has full support. For fixed ε this is O(log q log log q), improving the [logarithmic-squared bank](https://github.com/eliottcassidy2000/math/commit/aaa68b93a12004ac85233b178551e68484c868c8) and its physical connector expense. It is a rational-multiplier analogue of the classic [Chung–Diaconis–Graham, Random walks arising in random number generation, Ann. Probab. 1987](https://fanchung.ucsd.edu/mypaps/fanpap/88walks.pdf), which uses Fourier blocks and a separating sum of translated characters for the integer multiplier 2. We use integer rational-carry receipts instead of binary digit alternations.

**Sharp worst-case order.** For q_p=4^p±3^p, p→∞, and L periods of p bits, the total variation distance tends to 1 whenever
```
L ≤ log(p)/(-2 log η) − ω(1),
η=cos(π/4) ∏_(j≥0) cos[(π/16)(3/4)^j]
 ≈0.676503889058.
```
Thus the constant-TV mixing scale is Θ(p log p)=Θ(log q log log q), and the lower coefficient is about 1.2793708931 periods per natural log p. This is a lower pre-cutoff estimate, not a matching sharp constant or an exact cutoff theorem. The short exact-support banks for these moduli are a different question; the lower bound concerns typical fair bits, not possible selected witnesses.

## 1. Sparse carry receipts and Hölder over shifted blocks

For a nonzero character a modulo q let e_j be centered integer representatives of a r^j, j=0,...,b−1. Its one-block Fourier modulus is
```
g(a)=∏_(j=0)^(b−1) |cos(π e_j/q)|.
```
Define b−1 carries c_j=(4e_j−3e_(j+1))/q∈{−3,...,3}. The entire carry word is injective on the starting representative. Indeed if two words agree, their phase difference obeys 3Δe_(j+1)=4Δe_j over the integers, so 3^(b−1)|Δe_0; the interval of possible differences has length strictly below 2q, and |Δe_0|<q≤3^(b−1), forcing zero. Thus two different starting characters have different carry words.

Call a phase large if |e_j|≥q/7, and let k count large phases. As established in the preceding bank, k≥1: a block with no large phase would have every carry zero, hence e_0=0 by divisibility. If both ends of a transition are small, its carry is zero by |4e−3e'|<q. Hence at most 2k entries of the carry word are nonzero. By injectivity the number of characters with exactly k large phases is at most
```
Σ_(j≤2k) binom(b−1,j)6^j ≤ (1+6b)^(2k).
```
Meanwhile g(a)≤ρ^k.

For N=bt the Fourier modulus is ∏_(h=0)^(t−1) g(a r^(bh)). Apply generalized Hölder to the sum over nonzero a:
```
Σ_(a≠0) ∏_h g(a r^(bh))
 ≤ ∏_h [Σ_(a≠0)g(a r^(bh))^t]^(1/t)
 = Σ_(a≠0) g(a)^t
 ≤ Σ_(k≥1) [(1+6b)^2 ρ^t]^k.
```
The equality is exact because multiplication by r^bh permutes all nontrivial characters, also for composite q. Our choice of t makes the geometric ratio ≤ε/(1+ε), so the sum is ≤ε. Fourier inversion proves the stronger relative pointwise estimate, not merely TV≤ε/2.

Thus the bounded Collatz connector's extra physical step budget for a fixed odd progression 3^A q can be reduced to 3^A exp(O(log(q+2) log log(q+3))) at constant accuracy/full support, with multiplicative height expense exponential in that budget. This is independent of multiplicative order. An inverse-polynomial relative error target may require longer; the next section explains why.

## 2. Localized two-carry dipole and its translated family

Use σ=+1 for q=4^p−3^p and σ=−1 for q=4^p+3^p. Then r^p=σ mod q. Normalize one p-phase bank to the unit weights w_i=4^i3^(p−1−i), 0≤i<p. The nontrivial character x↦exp(2π i(1−r)x/q) has a localized signed phase profile. Let a0=3/4 and f_i=w_i/q. Then
```
v_i=f_i−f_(i+1)=−f_i/3,  0≤i<p−1,
v_(p−1)=f_(p−1)−σ f_0.
```
These are real lifts of its phase representatives. The final entry tends to 1/4; its preceding entries tend, read backwards, to −1/16, −(3/4)/16, ..., with a uniform geometric tail. For p large all magnitudes are bounded away from 1/2. The one-period Fourier modulus η_p=∏_i |cos(π v_i)| consequently tends to η above, with exponentially small error (the f_i are explicit powers divided by 1−σ a0^p). The product is positive and below one; the sum of squared tail phases is finite. This dipole retains a larger modulus than the simpler one-sided positive pulse.

For even L periods, subtract a fixed deterministic center. Each sign twist can also be removed in law by complementing the individual fair bit, because the centered bit distribution is symmetric. The law is then that of the integer centered sum Σ_i w_i Σ_(h=1)^L (B_ih−1/2) modulo q. Its characters at (1−r)r^j, 0≤j<p, have equal real mean μ=η_p^L. They are distinct and pairwise nonopposite for p≥3: (1−r) is a unit, and no 4^d±3^d for 0<d<p is a multiple of q. Thus the real test
```
F(x)=Σ_(j=0)^(p−1) Re χ_j(x)
```
has mean 0 and variance p/2 under uniform, and mean pμ under the centered bank.

For two translated profiles at cyclic distance d (1≤d≤p/2), the product-overlap bound is
```
Σ_i |v_i v_(i+d)| ≤ C[(3/4)^d+(3/4)^(p−d)].
```
This follows by summing the geometric tails on the two arcs; sign twists do not affect it. For real a,b, cos(a±b)−cos(a)cos(b)=∓sin(a)sin(b). The difference of two products of factors of absolute value at most 1 is bounded by the sum of individual factor differences. Hence the one-period coefficient for χ_jχ_l^{±1} differs, in signed real value, from the product of individual one-period cosines by at most C(3/4)^d. Taking Lth powers magnifies this by at most L (all factors lie in [−1,1]). Since L is even, this gives |Cov(Re χ_j,Re χ_l)|≤C L(3/4)^d.

A second bound controls nearby translates. Their sum and difference characters are nontrivial. At least one phase in each p-period is large (if none, every carry vanishes, including its cyclic or twisted seam, which forces zero). Their p-period modulus is therefore ≤ρ. Thus the same covariance is bounded by ρ^L+μ². Sum the two bounds by splitting at d0=ceil(2 log(L+2)/log(4/3)): nearby pairs contribute O(p log(L+2)(ρ^L+μ²))=O(p) uniformly, and far pairs O(p L(3/4)^d0)=O(p). The diagonal contribution is at most p. Along L→∞, L=O(log p), the two off-diagonal bounds are actually o(p), while the diagonal variance tends to p/2 by applying the nontrivial-character bound to 2χ_j. In particular Var_P(F)=O(p), with no thinning of the translates.

Chebyshev with threshold pμ/2 therefore separates the two distributions whenever pμ²→∞. This is exactly the stated pre-cutoff inequality (η_p differs exponentially little from η). For odd L use the next even number of periods: increasing the bit bank can only decrease TV from uniform, since it convolves by an independent bit. The loss of one period does not affect a diverging margin.

## 3. Verification and structural boundary

332 moduli 5≤q≤1000 coprime to six, 166,000 distinct nonzero character block words: all checked exactly for carry integrality, uniqueness, and the 2k support bound. A separate floating-point sum of one-block Fourier powers checked the quantitative inequality. Direct independent convolution on q_p of both signs for p=2..8 reproduced finite TV values after 3,4,5,6,8,12,16,24 periods. These small samples do not determine the asymptotic cutoff constant.

The primary [Chung–Diaconis–Graham argument, §5](https://fanchung.ucsd.edu/mypaps/fanpap/88walks.pdf) explicitly separates the two measures by the mean and variance of a sum of multiplicatively translated characters; here the rational 4/3 dipole supplies the larger pulse and the integer carry kernel supplies the short-block count. The archived [cyclic repunit geometric-disagreement calculation](https://github.com/eliottcassidy2000/math/blob/3189d1881e4f246465a69d2bbb92b1971365ec31/research/littlewood-repunit-carry-variance-cyclic-disagreement-spectrum.md) is another use of the same geometric overlap estimate, but for a different observable.

Open: the optimal leading TV mixing constant, exact support length O(log q) for general q, and control of the q-bank's absolute positive Collatz height. None of these modular laws proves pointwise descent.

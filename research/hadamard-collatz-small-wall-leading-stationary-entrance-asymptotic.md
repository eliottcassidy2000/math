# The stationary entrance rate is the leading continuous Collatz escape rate

Let R(b) be the continuous fair-bit survival rate for x↦x/2 or (3x+1)/2, killed at x≤b; by [the scalar reduction](https://github.com/eliottcassidy2000/math/blob/4c7805a764cf21dfb8a95519c418570663e58d15/research/hardy-collatz-envelope-exact-scalar-rate.md) this is also the two-coordinate envelope rate. Let F be the stationary CDF of the unkilled bit chain. Then
```
1 − R(b) = F(b)/2 + o(b)  as b↓0.
```
As F(b) is comparable to b, this says that the true escape rate is asymptotic to [Riemann's exact stationary entrance rate](https://github.com/eliottcassidy2000/math/blob/202b84831c9869c1df6bd16b820f001f76c1aa76/research/riemann-collatz-small-wall-stationary-entrance-law.md). In particular it gives the leading dyadic phase profile left open by [the linear-order bound](https://github.com/eliottcassidy2000/math/blob/31f7a41ed0ca44ef67740b205a2d1bcb904431fc/research/euclid-collatz-small-intercept-linear-survival-loss.md), without exchanging a Poisson-time limit with the infinite-time rate.

## 1. Pass to the post-odd clock

Work first from a finite post-odd height Y≥1/2; a fixed initial odd prefix only changes a constant. Between odd steps there are K even steps, with P(K=k)=2^{-k-1}, independently for successive blocks. The next post-odd height is
```
T_K(Y) = 3Y/2^{K+1} + 1/2.
```
A block from y is killed iff K≥ceil(log₂(y/b)). Hence its conditional killing probability is p_b(y)=2^{-ceil(log₂(y/b))}, and p_b(y)≤2b uniformly. This is the main advantage over sampling at arbitrary bits: a conditional start cannot be arbitrarily close to the small wall.

Fix an exponent 0<s<1 with (3/2)^s+(1/2)^s<2 (s=1/2 suffices). Then m=E[(3/2^{K+1})^s]=(3/2)^s/(2−2^{-s})<1. The stationary post-odd law ν exists by the backwards affine series (its s-moment is at most 2^{-s}/(1−m)). It has no atoms: if y were an atom of maximal mass, stationarity and the strictly positive probabilities of every K would require every inverse image 2^{K+1}(y−1/2)/3 to have that same mass. For y>1/2 these are infinitely many distinct points; y=1/2 has no inverse image in [1/2,∞). A probability law with atoms always attains its largest atom mass, so this excludes atoms entirely.

Write μ_j^b for the post-odd state after j complete blocks, conditioned on all of them surviving. For every sufficiently small b these laws have a uniform s-moment, since
```
E_{μ_{j+1}^b}Y^s ≤ (m E_{μ_j^b}Y^s + 2^{-s})/(1−2b),
```
and m/(1−2b)<1 uniformly as b↓0. The bound also holds for the fixed finite initial state.

## 2. Uniform surviving-law hazard

For j≥L, start with μ_{j−L}^b and run L **unkilled** blocks. The probability that at least one of these blocks dies in the killed process is ≤2bL by the union bound on first failure, so the unkilled endpoint law and μ_j^b differ in total variation by ≤2bL. Couple this unkilled endpoint to a stationary post-odd chain by using the same K's. Their expected distance to the power s is at most C m^L, uniformly in j and small b, by the moment bound.

The test function φ_b(y)=p_b(y)/b lies in [0,2] and is constant between the dyadic points b·2^k. On each fixed compact interval [1/2,M], the number of these points is bounded independently of b. For any δ>0, coupled values within δ have the same test value unless the stationary value lies within δ of a boundary, or outside the compact interval. The former event has probability at most O_M(1) sup_x ν([x−δ,x+δ]), which tends to zero by non-atomicity; the latter is controlled by the stationary moment. Take M large, δ small, L large, and finally b small. Including the total variation cost proves the following uniform statement: for every ε>0 there exist L and b₀>0 such that for 0<b<b₀ and all j≥L,
```
| E_{μ_j^b} p_b(Y) − E_ν p_b(Y) | ≤ ε b.
```
This persists arbitrarily far into the surviving process, not just up to a bounded rare-event horizon.

Let H_j(b) be survival through j full odd-to-odd blocks and f_b=E_ν p_b(Y). Their successive ratios are 1−E_{μ_j^b}p_b(Y), so, beyond L, the exponential bounds per block are 1−f_b±εb. In particular no existence of a quasi-stationary distribution is needed.

## 3. Return to the bit clock

For a stationary bit history the number J of trailing even steps since the most recent odd has the geometric law 2^{-j-1}, independent of its post-odd height Y, which has law ν. The stationary height is 2^{-J}Y. Thus F(b)=E_ν p_b(Y)=f_b. Also b/(2Y)<p_b(Y)≤b/Y, so F(b) is of order b.

Let N_t count odd bits among t fair bits, and set k_±=floor((1/2±δ)t), with δ=b^{1/4} for small b. Survival through t implies survival through k_- completed blocks unless N_t<k_-. Conversely survival through k_+ completed blocks implies survival through t whenever the k_+-th odd occurs at or after t; excluding N_t≥k_+ is a conservative way to enforce this. The two discarded binomial probabilities are ≤exp(−cδ²t) for large t at each fixed b. Since δ²≫b, they decay exponentially faster than the block survival bounds, even in the subtractive lower estimate. Taking t-th roots therefore sandwiches R(b) between
```
(1−F(b)−εb)^{1/2+δ}  and  (1−F(b)+εb)^{1/2−δ}.
```
First take t→∞ for each fixed b; then let b↓0 and ε↓0. The sandwich proves the stated formula. Combining with F(b)=F(2b)/2 for b<1/2 gives, uniformly in u∈[1/4,1/2),
```
(1−R(2^{-k}u))/(2^{-k}u) = F(u)/(2u) + o(1).
```
No claim about a specified positive integer orbit enters the argument.

# The rare-square escape law in wide blocks, without counting k² CRT classes

This answers the wide-block question from [the factorial-skeleton and rare-square note](https://github.com/eliottcassidy2000/math/blob/54ff30efd6b7f1b541a217eb5084636ef10eea6e/research/erdos935-growing-width-factorial-skeleton-rare-square-escape.md). Uniformly for fixed ε>0 and
```
N^(3/7+ε) ≤ k = o(√N),
```
the probability a uniform start n∈[N,2N) has a prime p>k in the powerful part of its k-site product is (1+o(1))/log k. Conditionally, with probability 1−o(1) the escaping prime is unique and has valuation two, and
```
Pr(p/k>t, j/k∈[a,b) | escape) → (b−a)/t
```
for t≥1 and 0≤a≤b≤1. This is a new wide regime, **not** a claim covering the middle range between the earlier quarter-power result and the present lower endpoint. It is unconditional and not the pointwise part of #935.

## Move from start classes to the two square multiples

Fix A>1. Let E_p be the event of a multiple of p² in the block, for distinct primes k<p,q≤Ak. Joint occurrence means two named integers u p² and v q² differ by less than k. Put U=ceil(3N/k²); the two cofactors satisfy 1≤u,v≤U and are comparable with constants depending only on A. Each ordered close pair of multiples belongs to at most k start windows. It suffices to count the prime points in the strips
```
k<p≤Ak,   |q−α p| ≤ C_A/v,   α=√(u/v).
```
Indeed factor the difference of squares and use q+α p≫_A k. A rational α cannot contribute to the actual close pairs: write u=c h², v=c l², with h,l coprime. A nonzero difference c(hp−lq)(hp+lq) has absolute value >k. Equality would force hp=lq, impossible for distinct primes p,q>k with h,l≤√U<k.

For irrational α, the elementary quadratic estimate is ||hα||≫_A 1/(v h): if z is the closest integer, the integer uh²−vz² is nonzero and the denominator in the difference-of-squares rationalization is O_A(vh). For a squarefree modulus d, and fixed residue classes r,s of p,q mod d, write p=r+d t and q=s+d w. The strip condition becomes
```
|w−α t−(αr−s)/d| ≤ C_A/(v d).
```
Use the [Erdős–Turán interval discrepancy inequality](https://math.rice.edu/~michael/teaching/426_Spr14/Kuipers_Nied_UD.pdf#page=128) on t in its interval of O_A(k/d) integers. The geometric sum at frequency h is O_A(min(k/d+1,vh)). Taking the cutoff H of order √((k/d+1)/v), or the trivial bound if this is below 1, gives error O_A(√(v(k/d+1))+v+1). The strip may contain an integer part of its length plus one wrapped fractional interval; counting that fractional interval gives the same error. Thus each residue pair has count
```
(2C_A/v)(A−1)k/d² + O_A(√(v k)+v+1),
```
uniformly in the translations r,s.

## Sieve before summing the cofactor pairs

For squarefree d, the condition d|pq occupies ν(d)=∏_(ℓ|d)(2ℓ−1) residue pairs. Let g(d)=ν(d)/d². The elementary Selberg upper-bound weights supported at d≤R, with λ₁=1, give a main factor at most 1/Σ_(d≤R,squarefree)∏_(ℓ|d)g(ℓ)/(1−g(ℓ)) and satisfy |λ_d|≤∏_(ℓ|d)(1−g(ℓ))^(−1)≤d². These follow by diagonalizing the quadratic form Σ λ_d λ_e g(lcm(d,e)). The denominator is ≫(log R)²: each prime contributes h(ℓ)=g(ℓ)/(1−g(ℓ)) ≥2/ℓ; restrict the product to primes ≤R^(1/10) and discard weights on d>R via the expected log d, which is at most (1/5+o(1))log R by Mertens. The full restricted Euler product is ≫(log R)².

Consequently the number of prime points per strip is
```
O_A(k/(v log² R) + R^(8+o(1))(√(v k)+v+1)).
```
Indeed the remainder for modulus [d,e] is multiplied by ν([d,e])≤[d,e]^(1+o(1)), and summing |λ_d λ_e| contributes at most R^6. The bound applies to the original primes since p,q>k>R. Summing over the O_A(v) comparable choices of u for each v≤U gives
```
O_A(kU/log² R + R^(8+o(1))(U^(5/2)√k+U³+U²)).
```
The width assumption implies U≤k^(1/3−δ) for some δ>0. Take R=k^η with fixed sufficiently small positive η depending only on δ. The error is then O(kU k^(−δ')) for some δ'>0. Multiplication by k/N for the possible starts yields Σ_(p<q) Pr(E_p∩E_q)=O_(A,ε)(1/log² k). This is the replacement for the short-width CRT pair bound.

## From pairs to the marked law

The single-event calculation is unchanged: Pr(E_p)=k/p²+O(k/N), and for p in (k,Ak] the sum of the errors is o(1/log k) since k=o(√N). Summing the individual estimate through √(3N) gives an upper bound (1+o(1))/log k; the tail p>Ak is at most (1+o(1))/(A log k)+o(1/log k). Bonferroni with the new pair estimate followed by A→∞ gives the sharp escape probability and asymptotic uniqueness. In this range p³>3N, so an escape has valuation two at its sole site. Replace the k individual residue classes by the (b−a)k+O(1) sites in the marked interval in the same first-moment calculation; the pair estimate is unchanged. This proves the joint law.

The reversible move is to name the two cofactors before summing: the original joint CRT system has k² classes per pair of primes, whereas a cofactor pair gives one quadratic irrational strip with discrepancy controlled by v. Neither proof relies on modeling the two prime events as independent.

**Critical-scale crosswalk.** [Weil](https://github.com/eliottcassidy2000/math/blob/4213604b58f11425a18e31e62bbf8b4f27f8eddf/research/weil-erdos935-square-escape-critical-sqrt-width.md) and [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/a1ada7569ca2a415219e8a950b1882aef1e73/abstract-concepts/erdos-935-square-escape-critical-root-width.md) derive the different first-moment law when k is asymptotic to a fixed multiple of √N. The cofactor-strip sieve above is uniform with a growing number of cofactors and itself also gives O(1/log² k) for the pair probability when k is a fixed multiple of √N. The Pareto first moment in this note does not apply at that scale. Archive analogies: [Berggren branch signs](https://github.com/eliottcassidy2000/math/commit/4950589d056a64f8807774cf7da893dcafcd63a0) for retaining labeled orbit parameters, [Mondrian contact projection](https://github.com/eliottcassidy2000/math/commit/0ff151575fd535e0ea363eeec10c9364fb383af5) for compressing redundant reports, and [Gilbreath two-sided shadows](https://github.com/eliottcassidy2000/math/commit/1b88f6b3a6b1cb5ce372ea3b63922b4d502558bb) for charging the original two-sided object before projection. These analogies are not arithmetic inputs.

# Quotient clocks tune the critical edits of an alternating completion

At the same edit budget, all intermediate macroscopic laws between a block and completely scattered edits occur. On the odd Mersenne carousel clocks k=2^d-1, d=1,2,4,..., fix c>0 and any 0<alpha<=1. There is a deterministic mask of h~c k/log k changed signs of the alternating completion such that its normalized deficit M_k=(k-2D_k)/sqrt(k) against a uniform completion satisfies
```
M_k -> |N(0,1)| + 2 sqrt(2 c alpha)   in distribution.
```
The mask is pulled back from a cyclic quotient of size m=k^(alpha+o(1)). There is also an independent Gumbel fluctuation at the finer scale, with *m* one-sided phases, not k or 2m.

This continues [Lagrange's deterministic scattering and critical endpoint](https://github.com/eliottcassidy2000/math/commit/faaca5b92ffbf4c8de03370a1bde10e85618fcea) and the [Fermat divisor tower](https://github.com/eliottcassidy2000/math/commit/a514e725bb8769c41b2ed7569f7ce1439ac4e930). This is not the bit-stretching/Pickands mesh transition: the critical edit budget stays fixed and the same-scanned mask repeats *exactly* along its kernel.

## Choose the quotient and its mask

Write d=2^j and k as the product of F_i=2^(2^i)+1 for 0<=i<j. These identities do not require any of the factors to be prime. Choose factors indexed by the binary digits of alpha at scales 2^i/d, or all of them for alpha=1. Their product m divides k and log m/log k -> alpha, because log(F_i)=2^i log 2+O(2^(-2^i)) and the total rounding loss is at most one binary unit. Pull back a mask E in Z/m along the quotient Z/k -> Z/m. Its density delta=|E|/m is also h/k.

For existence, draw E as a Bernoulli subset of density p=c/log k. Uniformly over nonzero shifts j mod m, bounded differences give
```
||E|-mp| <= K sqrt(m log m),
||E intersect (E+j)|-mp²| <= K sqrt(m log m).
```
Indeed the intersection expectation is mp² and one selector changes at most two summands, independently of the order of j. A union bound for a large absolute K proves existence; select the first passing mask lexicographically to make the sequence deterministic. In particular delta~c/log k. The mask has no smaller period for large k: such a period would make that shift's overlap equal to |E|, contrary to the estimates since m is polynomial in k.

## Exact shared read and jointly Gaussian extremes

Changing from alternating to constant by the odd-clock parity gauge makes the shifts ordinary cyclic shifts with a possible global sign. For iid target signs eta_x, set Z=k^(-1/2) sum eta_x and, with j read mod m, define
```
W_j = sum_x (1_{x mod m in E+j}-delta) eta_x / sqrt(k delta(1-delta)),
sigma = 2 sqrt(delta(1-delta)).
```
The k absolute reads reduce to m, with exact formula
```
M_k = max_j |(1-2delta) Z - sigma W_j|.
```
The W_j have unit variance and zero covariance with Z; for j != l their covariance is
```
[ | (E+j) intersect (E+l)|/m - delta² ] / [ delta(1-delta) ].
```
Its absolute value is O(log k sqrt(log m/m)), hence polynomially small. The high-dimensional [rectangle CLT](https://arxiv.org/abs/1412.3661) replaces (Z,W) by its Gaussian vector with uniform rectangle error o(1): the normalized summands before the factor k^(-1/2) are bounded by O(delta^(-1/2)) and have unit coordinate variances, so the usual bounded-entry bound has numerator O(log^7(km)/delta)=o(k). For the Gaussian vector Z is independent of W. The [Gaussian rectangle/maximum comparison](https://arxiv.org/abs/1301.4807) replaces the W_j by independent standard normals with error tending to zero for bounds on max W and max(-W) jointly: duplicate positive and negative rows, whose antipodal covariance -1 already agrees exactly between the two arrays, subtract the two coordinate thresholds, and compare maxima using the maximum covariance deviation. This works even for the singular sign-doubled representation. For independent normals the joint probability of the two maximum bounds is (1-barPhi(u)-barPhi(v))^m; hence at b_m defined by m barPhi(b_m)=1, the pair
```
(b_m(max W_j-b_m), b_m(max(-W_j)-b_m))
```
converges to independent standard Gumbels, jointly independent of the limiting Z. The comparison with uniform target classes instead of iid words changes probabilities by an exponentially small amount (short twisted orbits).

The larger sign branch is determined by the sign of Z with probability tending to one. Indeed the difference of the two centered extreme corrections is O_P(sigma/b_m)=o(1), whereas on |Z|>epsilon the gap from the common term is at least 2(1-2delta)epsilon; take epsilon to zero after k tends to infinity. Thus
```
( Z, (b_m/sigma)[ M_k - (1-2delta)|Z| - sigma b_m ] )
     -> ( N(0,1), Gumbel ),   independently.
```
The signed choice preserves the Gumbel because the two candidates have the same limit and are jointly independent of the limit of Z. Finally sigma b_m -> 2 sqrt(2 c alpha). Fine-scale Z uses the sampled marked target's alternating score channel in the chosen chart; its absolute value is invariant under shifts and global sign, so the displayed deficit correction is also a class statistic. This distinguishes physical edit mass, quotient phase count, and the limiting law. At alpha=1 it matches fully scattered critical edits; any alpha in (0,1) gives a strict interpolation.

The exact quotient, sign gauge and conserved shared term continue the same session's historical arc swapping [58028fa](https://github.com/eliottcassidy2000/math/commit/58028fa23f45ca4dd4f98784760129c63246e469), dynamical defect split [420295b](https://github.com/eliottcassidy2000/math/commit/420295b08067e03a46efcee31b95f852da3ac0df), and surviving core [c3f620d](https://github.com/eliottcassidy2000/math/commit/c3f620d8f6509f75a59bc0fbc8e28931017287fc). This is an ambient distance result for carousel completions, not a claim about pointwise Pollock or absolute shtukas.

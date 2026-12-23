# Sharp approach to the infinite Pollock local cap

Standalone pure mathematics pass 000069 (manifest worst-case decoding to LPN; source methods excluded). This is an asymptotic refinement of the proven global density upper bound, not a model of actual representation multiplicities.

## The theorem
Let c=Γ(4/3)^3, P_Y the product of the GOOD-prime tetrahedral ternary local densities through p≤Y on independent Haar residues, and P their limiting product. Let f be the smooth density of log P established in the preceding proof. Set A_Y=E min(1,cP_Y), A=E min(1,cP). Then
  A_Y−A ~ 5 f(−log c)/(2Y log Y).
In particular f is everywhere positive. This gives the exact first-order price of omitting the prime tail. It does not claim the limiting cap A is the true upper density; it is a rigorous upper bound on that density.

## Local variance and tail control
Write X_p=log ρ_p. For smooth digits, ρ_p−1=(M−1)/p+T_p/p², with M's limiting seven-point law of mean 1 and variance5. The singular digit set has size at most four and |ρ_p−1|=O(1/p) uniformly, so it only contributes O(p^−3) to the second moment. Therefore E(ρ_p−1)^2~5/p². Since Eρ_p=1, Taylor expansion gives
 EX_p~−5/(2p²), Var X_p~5/p².
For the independent tail V=Σ_{p>Y}X_p, put σ²=Var V. By the prime number theorem and partial summation, σ²~5/(Y log Y), EV~−σ²/2, E exp(V)=1. The maximal centered summand is O(1/Y); standard expansion of the moments of a sum of independent bounded mean-zero summands gives E|V|^(2r)=O_r(σ^(2r)) for each fixed integer r (each appearing index must occur at least twice, and 1/Y=O(σ)). Taylor expansion of the local exponential moments gives uniform bounds on E exp(k|V|) for any fixed k. These bounds also follow first for finite tails, then by uniform integrability.

## Local distribution of the partial product
Let W_Y=log P_Y, W=log P. For |t|≤Y/20 the characteristic function of W_Y has the same uniform bound O(exp(−c|t|/log(2+|t|))) as in the full-product proof: the controlling prime interval [10|t|,20|t|] is still present. Since W=W_Y+V independently and |1−E exp(itV)|≤|t||EV|+(t²/2)E V², the standard Esseen smoothing inequality against the bounded continuous density f gives a uniform CDF bound
 sup_x |F_Y(x)−F(x)| ≤ O(1/Y)+O(σ²)=O(1/Y).
Specifically truncate at Y/20, integrate the displayed characteristic-function difference divided by |t|, and use the integrable uniform decay. No assumption that the finite partial product has a density is involved.

## The kink calculation
Put k=−log c and g(x)=min(1,x). By E exp(V)=1,
 A_Y−A=E K_V(W_Y),
where for v>0 the function K_v(w)=exp(w−k+v)−1 on k−v<w<k and zero elsewhere, and for v<0 K_v(w)=1−exp(w−k+v) on k<w<k−v and zero elsewhere. This follows by subtracting the linear tangent of (x−1)_+ and using independence. Each kernel is nonnegative, with total variation ≤2(exp(|v|)−1), and its area on the real line is exp(v)−1−v. The CDF bound permits replacement of W_Y by W in the integrated kernel with error O(Y^−1 E[exp(|V|)−1])=O(σ/Y)=o(σ²).

By continuity of f at k, the average integral against f equals f(k)E(exp(V)−1−V)+o(σ²). Explicitly, for |V|≤δ use the modulus of continuity of f on [k−δ,k+δ]; for |V|>δ, the kernel area is O(V² exp(|V|)), and its expectation restricted there is O_δ(σ⁴) by Cauchy–Schwarz, eighth moment and exponential-moment bounds. Now E(exp(V)−1−V)=−EV~σ²/2, yielding the formula.

## Positivity
Divide the ordered good primes into alternating halves. Each half contains a positive fraction in [10|t|,20|t|] as |t| grows, so each separate log-product has a continuous smooth density by the same atom argument. Both halves have full support on R: after any finite prefix fix a positive-probability attainable value, then choose from the two positive-probability atoms M=−2 and M=7 at each sufficiently large later prime. Their log values are respectively −3/p+O(p^−3/2) and +6/p+O(p^−3/2). The sum of the lower choices goes to minus infinity and the upper choices to plus infinity since each half has divergent prime harmonic sum. Starting with all lower choices over a long finite segment, changing one prime at a time increases the sum by O(1/p), arbitrarily small after a large start; hence one can reach arbitrarily close to any specified number. The remaining random tail is arbitrarily close to zero with positive probability by its vanishing variance/mean. Every open interval thus has positive probability. Convolution of either half's nonnegative continuous density (positive on some open interval) with the other full-support law is strictly positive everywhere. In particular f(k)>0.

Three niche archive ideas: Gauss circle discrepancy's boundary-layer correction, MRB's signed truncation tail, and the Cramér–Gilbreath probability-vs-physical-radius fence (here the tail acts only across a thin coverage boundary). Fermat's exact elliptic trace aliases and the all-nine class population give the local variance5; the sharp rate depends only on the kink at the global cap, not on a putative independence of actual representations.

Preceding proofs https://github.com/eliottcassidy2000/math/commit/f1608161f692983f7267e6a60f220693ef327978 and https://github.com/eliottcassidy2000/math/commit/c0751069dc5cf8986139768638cae30aeeb976a1 .

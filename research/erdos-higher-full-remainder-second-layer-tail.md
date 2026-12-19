# The remainder after removing r-th powers has its own sharp tail

Use the notation of the [higher-full block law](https://github.com/eliottcassidy2000/math/blob/41e95a9c42fa6118ecd3dacf01cf947466ca79b7/research/erdos-higher-full-block-tail-and-power-range.md). Fix r≥2, k≥1. Write each site part uniquely as B_r(n+i)=A_i^r V_i with V_i r-th-power-free. Keep the *physical* remainders V_i, not the signed convolution labels. For T=P or Q, in the stationary model condition on T>Y. As Y→∞, the tuple (V_i) has a limit in total variation.

Its law consists of independent prime addresses with the tilt p^(α L_p), α=(r−1)/r. Here L_p is the block exponent for the chosen T; the V_i exponents always use the actual **site** valuations. Let V=∏V_i in this limiting law and J=k(r−1). Then a second sharp tail holds:
```
Pr(V>Z) ~ [r G(1/r) / ((J−1)! ((r−1)!)^k)] Z^(−1/r)(log Z)^(J−1),
G(s)=∏_p { E_tilt[p^(s e_p)] ∏_(j=1)^(r−1)(1−p^(−1−j/r+js))^k },
e_p=Σ_i[(v_p(n+i) mod r) 1_{v_p(n+i)≥r}].
```
In particular for r=2 this is the squarefree cubic marker: B₂=A²V³ in the usual squarefull factorization if A is adjusted by dividing the canonical A_i by V_i. The tail of that marker itself has exponent 1/2 and log power k−1. At general r the secondary pole counts **k(r−1)** named site-and-remainder slots, not k.

On each fixed prime bank the second conditioning V>Z, Z→∞, further weights the same local address by p^(e_p/r). For every p≥k, the nonzero residue types 1,…,r−1 are **exactly equiprobable** after this second tilt (also individually for each named site). This is an iterated limit, not a uniform asymptotic for two simultaneous moving thresholds.

## First transfer: finite bank to the actual whole remainder

The fixed-bank tilt follows by removing the finitely many local factors from the square-pole argument (at general r use ζ(r−rs)^k). For each bank value, apply the tail law to the product of unmarked prime factors at the rescaled threshold. The upper bound C Y^(−α)(1+log Y)^(k−1) supplies domination by the local moment at α; the denominator tail has positive leading constant. This is the extension of the [named allocation and fixed-prime tilt](https://github.com/eliottcassidy2000/math/blob/95d78ed07545816fe77c5f48485f82dc4c93f1a9/research/erdos-powerful-block-tail-allocation-and-prime-tilt.md).

The essential new bound is uniform over large primes even *before* taking Y→∞. Write T=T^(p) p^L; the prime-deleted variable is independent of its p-address and is stochastically dominated by T. For p≥k, modification of a remainder needs L=a≥r+1 at the unique p-divisible site. Apply the tail upper bound at Y/p^a, interpreting it as a bound by a constant times Y^(−α)p^(αa)(1+log Y)^(k−1) even when Y/p^a<1. Dividing by the first tail gives
```
Pr(e_p>0 | T>Y) ≪_(r,k) Σ_(a≥r+1) k p^(−a)p^(αa) ≪_(r,k) p^(−1−1/r).
```
The sum over p>z tends uniformly to zero. Exponent remainders at the finitely many retained primes have a finite menu, so the finite-bank convergence upgrades to total variation for (V_i). The empirical named-tuple-and-seam estimate underlying the higher-full law gives the same first conditional convergence for Y→∞ with Y≤X^(r/(r+1)−δ). Here (V_i) is a deterministic function of the named site parts; the CRT inversion in that estimate already retains those site parts.

## Second tail: all residue channels arrive at the same pole

For p≥k at a specified site and any j=1,…,r−1, summing a=r+j+mr against the local tilt yields exactly
```
ρ_(p,i,j)=p^(−1−j/r) / E[p^(α L_p)].
```
Indeed the original valuation weight is (1−1/p)p^(−a); its factor 1−1/p cancels the geometric sum at tilted step r. The denominator is 1+O_(k,r)(p^−1). For the limiting V, the large-prime moment factor is 1+Σ_(i,j) ρ_(p,i,j)(p^(js)−1). Extract the J zeta factors ζ(1+j/r−js), one per (i,j). In coefficient norm the residual is absolutely summable at any real σ=1/r+η with 0<η<1/(2(r−1)): the linear errors are O(p^(−2+(r−1)η)), the products of two leading terms O(p^(−2+2(r−1)η)), and the subtracted constants are summable. Small-prime factors are finite polynomials in p^s because the remainders are capped. Their product is G(s), with G(1/r)>0.

For the extracted factors, set a separate m_(i,j) at each slot, with represented size m_(i,j)^j and weight m_(i,j)^(−1−j/r). To compute their product tail above Z, sum one j=1 coordinate last. If A is the product of the other sizes and A≤Z^(1−ε), its tail is uniformly (r+o(1))(Z/A)^(−1/r). The other coordinates then have harmonic weights 1/m_(i,j); their logarithms j log m_(i,j)/log Z have limiting Lebesgue measure divided by j. The region with sum of those coordinates ≤1 contributes simplex volume 1/(J−1)!. The band 1−ε through 1 costs O(ε) in the limiting normalized count. The part A>Z has one fewer log power, by the same harmonic estimate in J−1 slots (or induction starting with a single power). This proves the tail of the extracted factors with constant r/((J−1)!∏_(i,j)j), including J=1 by the single harmonic tail directly.

Finally convolve with the signed absolutely summable coefficients of G. The uniform bound for the extracted tail is C Z^(−1/r)(1+log Z)^(J−1); absolute summability above 1/r gives dominated convergence and the G(1/r) factor. Marking a finite prime bank and deleting it before this step gives the secondary tilt exactly as at the first step. At p≥k the weight p^(j/r) cancels the residue dependence in ρ_(p,i,j), proving the equiprobability.

Archive cues: the [Pell signed-cycle seam](https://github.com/eliottcassidy2000/math/blob/98bedd1f7109bd43a50ce5c143a8afed2e48eecc/research/erdos935-pell-mark-signed-cycle-obstruction.md) keeps overlapping prime choices on one address; the [Petersen nonempty sum menu](https://github.com/eliottcassidy2000/math/blob/581b406b1371e3e57f31d0fc111d2b23cba14e64/research/graphic-charge-false-twin-exterior-rank-gap.md) suggests distinguishing the intrinsic remainder from an auxiliary cancellation label; the [guarded ternary allocation](https://github.com/eliottcassidy2000/math/blob/e902889af448c3e84dd6b3887a47cc4b0d78702b/05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md) motivates keeping the named (site,residue) slots until the pole is extracted. This local result, including its empirical first conditioning, does not bound every start in either Erdős problem.

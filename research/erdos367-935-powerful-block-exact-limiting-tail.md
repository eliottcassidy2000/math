# Exact density tail for colliding powerful parts (Erdős #367 and #935)

This proves a limiting distribution and its sharp tail, not the moving-threshold pointwise conjectures. The supplied [#367 Lean source](https://github.com/Foundation-0/math0/blob/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures/lean/Erdos367FromAbc.lean) routes the main upper bound through the premise `FCAbc` and the radical bound. The corresponding [#935 source](https://github.com/Foundation-0/math0/blob/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures/lean/Erdos935FromAbc.lean) uses the same premise for the upper bound and has a separate unconditional Pell argument against the constant-times-square bound. This note supplies a different unconditional result, independent of that premise. The Pell result is also discussed in [Feng et al. §4.2](https://arxiv.org/html/2601.22401v3#S4.SS2). No Lean replay is claimed here.

Fix k≥1 and r≥2. Write B_r(x)=∏_{v_p(x)≥r}p^{v_p(x)}. Consider either weight
$$
P(n)=\prod_{i<k} B_r(n+i),\qquad Q(n)=B_r\!\left(\prod_{i<k}(n+i)\right).
$$
Set α=(r−1)/r. For X uniform in the p-adic integers, let W_p be the p-power part of the chosen weight at X, respecting the simultaneous shifts. Define
$$
L_W=\prod_p (1-p^{-1})^k\,\mathbf E(W_p^\alpha).
$$
This product converges to a strictly positive finite constant. The natural density D_W(Y) of n with W(n)>Y exists for every fixed Y≥1 and
$$
D_W(Y)\sim\frac{L_W}{(r-1)r^{k-1}(k-1)!}\frac{(\log Y)^{k-1}}{Y^\alpha}\qquad(Y\to\infty).
$$
In addition, condition on W(n)>Y and then let Y grow after taking natural densities. At any fixed finite set of primes, the p-adic local laws converge jointly to independent laws tilted by W_p^α. This identifies the local collision bias inside the tail, not just the tail size.

## Proof

For finitely many primes and finite valuation cutoffs, the local variables have the independent CRT law (all residue classes are equally frequent). Removing a valuation cutoff at a fixed prime costs at most k/p^E in density for cutoff E. For p>max(k,M), a contribution needs p^r | n+i for at least one i, since p cannot divide distinct shifts. Among n≤N the number of affected starts is at most
$$
kN\sum_{p>M}p^{-r}+O_k((N+k)^{1/r}).
$$
Taking N→∞ first, then M→∞, proves the density identification with the almost surely finite independent Euler product of W_p. The same argument keeps any prescribed finite set of local residue marks.

Let μ be the resulting probability measure on positive integers. At p>k the local integer-coordinate Dirichlet series is
$$
F_p(s)=1-k/p^r + k(1-1/p)\sum_{e\ge r}p^{-e(1+s)}.
$$
Factor off ζ(r+rs)^k. More explicitly let h_p be the local signed series F_p(s)(1−p^{−(r+rs)})^k, and h the multiplicative convolution of their coefficients. In the boundary norm ||a||_α = Σ |a(j)|j^α, multiplication of Dirichlet series is submultiplicative. For p>k, cancelling the e=r coefficient gives
$$
\|h_p-\delta_1\|_\alpha=O_{k,r}(p^{-1-1/r}).
$$
Indeed the bulk first coefficient before cancellation is k(1−1/p)/p in boundary norm, the e>r mass is O(p^{−1−1/r}), and all powers from the finite factor after first order sum to O(p^{−2}). For each p≤k the local norm is finite: once one shift's valuation exceeds max_{i≠j}v_p(i−j), the others are bounded and the remaining geometric tail has ratio p^{−1/r}. Thus Σ|h(j)|j^α<∞, and Σh(j)j^α=L_W>0 because each local factor is positive and the deviations are summable. All convolutions here are also finite on each fixed integer coefficient.

The ζ factor is supported on a^r with coefficient d_k(a)/a^r, where d_k is the k-fold divisor function. The elementary divisor summatory estimate gives Σ_{a≤U}d_k(a)∼U(log U)^{k−1}/(k−1)! (for k=1 use floor U). For completeness, induction uses d_k=1*d_{k−1}, sums the main term via Σ_{a≤U}(log(U/a))^{k−2}/a, and controls the floor error for k=2 by O(U); for k≥3 the same induction bounds the sum of prior errors by O_k(U(1+log U)^{k−2}). Partial summation gives its supported measure's tail
$$
J(Z)=\sum_{a^r>Z}\frac{d_k(a)}{a^r}
\sim\frac{Z^{-\alpha}(\log Z)^{k-1}}{(r-1)r^{k-1}(k-1)!}.
$$
The same proof gives an upper bound by a constant times Z^{−α}(1+log Z)^{k−1} for Z≥1, and J is bounded for Z<1. Now D_W(Y)=Σ_j h(j)J(Y/j). After division by Y^{−α}(log Y)^{k−1}, the term for each fixed j converges and is bounded uniformly (Y≥e) by C|h(j)|j^α. Dominated convergence proves the displayed asymptotic, including its constant. For local marks, remove the finitely many relevant prime factors first and reinsert their local measures restricted to the marked events. The same boundary-norm proof computes the ratio as the product of E(1_event W_p^α)/E(W_p^α), proving the tilt.

## The first collision is visible in the leading constant

For r=2,k=3 only p=2 can repeat across slots. At n odd, n+1 is the only even slot. When its valuation is 1, an event of mass 1/4, neither weight has a binary contribution. At n even, one outer slot has valuation e≥2 and the other has valuation 1; each placement of the former has mass 2^{−e−1}. Thus for S=Σ_{e≥2}2^{−e/2}=1+1/√2,
$$
L_Q/L_P=\frac{1/4+(1/2+\sqrt2)S}{1/4+(3/2)S}=1.25158031849\ldots.
$$
The two conjectures have equivalent pointwise upper-bound exponents: for each prime p, the valuation difference between Q and P is at most the number of first-power carriers, hence at most k, and it is zero for p>k. Therefore 1≤Q/P≤∏_{p≤k}p^k. But replacing Q by P changes the leading tail constant, even for only three consecutive slots.

## Transfer and scope ledger

- The October [Lucas carry/radical result](https://github.com/eliottcassidy2000/math/commit/cea096cffb996cc8277011da0daea5bbb14f6755) suggested retaining the first-power marks that a radical-only state discards. Here the correction becomes a finite set of prime-local factors, not a Lucas carry.
- The autumn [joint clock obstruction](https://github.com/eliottcassidy2000/math/commit/44422c827ac6a74b9f6d6fdcbeebfb11213e0894) suggested preserving joint rather than marginal labels: small-prime local averages must use one shared residue of n, not independent residues for the k slots.
- The June [tournament certificate toolkit reflection](https://github.com/eliottcassidy2000/math/commit/475aab8ceb4b1b809f30696f640ee25f9b924856) cautions against transporting a successful statistic outside its scope. Here proving the law of almost every residue class cannot exclude a zero-density exceptional sequence; the unconditional Pell family is exactly such a warning for the stronger conjecture.
- Atlas starting point: [shared height](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/shared-height) prompted separating a fixed cutoff from a growing height condition. Passing to density with fixed Y before growing Y is essential here, not a proof of W(n)<n^{2+ε} eventually.

The [sharp block conversion](https://github.com/eliottcassidy2000/math/blob/8b6a089a71e601e1dfa2e5d86c1771d8a0d81205/research/erdos-367-935-sharp-marked-block-conversion.md) independently pins down the maximum finite multiplier; the [moving-threshold exceptional-set result](https://github.com/eliottcassidy2000/math/blob/b7ea64cc370e9c00fd3e58fa32c8909f4a6c629d/research/riemann-erdos367-935-unconditional-two-thirds-exceptional-set.md) supplies a different kind of control. Neither is being inferred by interchanging the two limits here.

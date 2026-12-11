# The switching-quotient cycle profile extends strictly past c=1
2026-12-11 · Nemenyi

For the [transitive arc-flip process modulo relabeling and cut switching](hadamard_tournament_switching_arc_flip_cutoff_cycle_profile_20261211.md), put c=n exp(−4t). The exact lognormal likelihood profile holds for every fixed **0<c<1.001**, not just c<1:
```
lim TV = 2 Φ(√V(c)/2)−1,
V(c)=Σ_(ℓ≥4 even) c^ℓ tr(K^ℓ)^2/(2ℓ),
K(x,y)=sgn(y−x) on [0,1].
```
In particular c=1 is not a singularity of the full likelihood profile. The interval from 1.001 to the [cycle separation threshold π²/4](https://github.com/eliottcassidy2000/math/commit/962bb0c487f0d3af69e99229486d443a27fe77e6) remains unresolved. The extension is small but unconditional.

## 1. Keep the signs of the two-order kernel

Under the stationary labeled fair-edge law, square the orbit-averaged likelihood and use independence of edges. Two independent latent orders can be sampled by iid pairs Z_i=(x_i,y_i) uniform on [0,1]^2. The product of the two independent switch labels at i is a fair sign σ_i. The likelihood second moment is
```
E_(Z,σ) ∏_(i<j) [1 + (c/n) σ_i σ_j L(Z_i,Z_j)],
L((x,y),(x',y')) = sgn(x'−x) sgn(y'−y).
```
All factors are positive for large n. Pointwise, their product is at most exp(Σ_(i<j) A_ij σ_i σ_j), where A_ij=(c/n)L(Z_i,Z_j) for i≠j, with zero diagonal. The continuum operator L=K⊗K has norm 4/π², using the [odd Fourier eigenbasis](https://github.com/eliottcassidy2000/math/commit/962bb0c487f0d3af69e99229486d443a27fe77e6). Bounding all coefficients by absolute values at this stage would lose precisely that advantage.

## 2. Typical locations: a uniform quadratic mgf

Partition each coordinate into r=40 equal bins and let ε=1/12. Say the assignment is good if every one of the r² cells contains at most (1+ε)n/r² labels. Its complement has probability at most r² exp(−n/691200) by the binomial multiplicative Chernoff bound. On the good event the normalized matrix L_n/n has operator norm at most
```
(1+ε)(4/π²+2/r).
```
To see this, replace K by its conditional expectation on the bins (the sign on unequal bins, zero on a common bin), and tensor the two replacements. The discrete matrix of the resulting projected continuum operator on the uniform grid has norm at most 4/π². The empirical grid replaces uniform weights by multiplicative factors at most 1+ε, so its weighted symmetric version has norm at most (1+ε)4/π²; duplicating sample rows does not change the nonzero spectrum. The error is supported on pairs sharing a coordinate bin. Each row has at most 2(1+ε)n/r such entries, each of magnitude at most one, giving the stated row-sum bound. At c≤1.001 this implies ‖A‖_op≤β<1/2, uniformly.

For completeness the sign quadratic then has a bounded mgf by an elementary decoupling. Take a uniform random bipartition S,T of the indices (assign each independently), and write D=A_(S,T). Exactly half of each unordered pair's weight survives on average, so Jensen bounds the mgf of Σ_(i<j) A_ij σ_i σ_j by the average mgf of 2σ_SᵀDσ_T. Conditioning on σ_T and using cosh u≤exp(u²/2) gives E exp(2‖Dσ_T‖²). A Gaussian linearization of this squared norm followed by the same cosh inequality bounds it by det(I−4DDᵀ)^(-1/2). Its logarithm is at most 2‖D‖_F²/(1−4β²)=O(1), because each entry of A is at most c/n in magnitude. All bounds hold uniformly over the good assignments.

## 3. Rare locations: the small Curie–Weiss free energy pays their cost

For arbitrary locations, expand the quadratic mgf using cosh(A_ij)(1+σ_iσ_j tanh(A_ij)). Only even-degree supports survive averaging. Taking absolute values bounds it by the all-positive Curie–Weiss mgf with every off-diagonal coupling c/n. If m=n⁻¹Σσ_i, each magnetization type has probability at most exp(−n I(m)), where the sign entropy I(m)≥m²/2+m⁴/12 (expand the elementary binary entropy). Dropping the constant −c/2 in the quadratic, this gives a bound
```
(n+1) exp[(3/4)n(c−1)_+²]
```
by maximizing the quartic bound in m. At c=1.001 its exponent coefficient is 3/4,000,000, strictly below 1/691200. Thus the rare-location contribution tends to zero uniformly for 0<c≤1.001. Combined with the typical bound, the full squared likelihood norm is uniformly bounded throughout that closed interval.

For any fixed c<1.001, use a larger c'≤1.001 in the Walsh tail estimate of the [original profile proof](hadamard_tournament_switching_arc_flip_cutoff_cycle_profile_20261211.md). The degree >k squared tail is at most (c/c')^k times the squared norm just bounded. The fixed-degree Wick limit is unchanged, and V(c) is finite throughout the extended interval. Uniform integrability gives exactly the same lognormal TV formula. The argument does not establish the profile at the new endpoint 1.001 itself.

The [spectral-separation calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796958279135119) supplied the right signed kernel, and the [filling-versus-mixing discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796958214507259) suggested keeping exceptional configurations distinct from the typical dynamics. Here the simple unsigned bound is used only on an exponentially rare event, where its small positive free energy can be paid by the location entropy.

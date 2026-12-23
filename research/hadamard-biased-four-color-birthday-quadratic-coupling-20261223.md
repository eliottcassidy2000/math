# Four-color birthday transport beyond uniformity: exact biased increment law and second-order coupling

Shannon's [birthday renewal and independent leading cut fluctuations](https://github.com/eliottcassidy2000/math/commit/fdd7854348ba1778c770913d88a96945997394cf) on the no-repeat palette has an exact nonsymmetric extension at four colors. Identify the four labels with F2²; take iid increments from its three nonzero elements, with arbitrary positive probabilities p_1,p_2,p_3 (sum1). The resulting tape never repeats adjacent colors. This is a precise biased null model, not a claim about actual prime-ending transition probabilities.

Let ν_n be the first-return interval hitting count (before multiplying by the fixed fault-distance D) and N_i the count of each increment through n steps. Set
 Z(p)=sum_i p_i/(1−p_i²), 
 ρ(p)=Z(p)/(1+Z(p)).
Then the exact limiting bank density is ρ(p), with uniform minimum 9/17. In addition the exact second-order coupling at uniform p is
 lim_{n→∞} Cov(ν_n, (1/n) sum_i (N_i−n/3)^2) = 42/289.
Thus leading Gaussian independence does NOT mean the return count and cut register are independent at the next order. Their first nonvanishing coupling is a positive quadratic imbalance. 

## 1. Markov renewal: the previous increment is the complete state

After a hit, the inspected prefix already contains two distinct colors. Translate them to 0,a; record the previous increment type a. The next repeat occurs after J=1,2,3 additional increments:
- next type a immediately repeats (J=1, terminal increment a);
- next type b≠a reaches fresh color c=a+b; then type b or c repeats (J=2 and terminal type b or c);
- if after b the next type is a, it visits the fourth color b (J=3 after any next type e, which must repeat).
Because fresh raw increments are independent, these are the complete transition laws. For each a,
 P(J=1,end=e)=1[e=a]p_a;
 P(J=2,end=e)=1[e≠a] p_e(1−p_a);
 P(J=3,end=e)=p_a(1−p_a)p_e.
Therefore K_ae=p_e(1−p_a²)+1[e=a]p_a². It is a sticky-reset chain: hold with p_a², otherwise sample p. Its stationary law is π_a=p_a/[(1−p_a²)Z]. Also E[J|a]=2−p_a², hence
 μ=E_π J=2−sum π_a p_a²=1+1/Z.
The renewal rate is 1/μ=ρ. It uniquely minimizes at uniform since x/(1−x²) is strictly convex for x>0 (second derivative 2x(3+x²)/(1−x²)^3), and maximizes in the limiting single-increment regime where repeats occur every two colors and hits every step. For p_i=1/3 this recovers μ=17/9.

There is even a closed variance compiler for any p. Set μ_a=2−p_a² and h_a=1−1/[Z(1−p_a²)]. Then sum p_a h_a=0 and (I−K)h=μ_a−μ. The centered martingale increment is J−μ+h_end−h_start, yielding the interarrival variance rate exactly
 V_J=sum_{a,e,j} π_a P(J=j,end=e|a)(j−μ+h_e−h_a)^2.
The additive Markov CLT and inversion of renewal times give ν_n variance coefficient V_J/μ³. All terms are explicit rational functions of p. Uniform p gives h=0 and Shannon's 396/4913. No iid-renewal assumption is made away from the uniform point.

## 2. Joint fluctuation slope

Write the exponential tilt of increment probabilities p_i(θ)=p_i exp(θ_i)/sum p_j exp(θ_j). For a fixed n, differentiating the finite iid product measure gives
 ∂_{θ_i} E_θ ν_n = Cov_θ(ν_n,N_i).
The finite-state chain on current color and visited set since last hit is irreducible and aperiodic for all strictly positive p (same transition support as in Shannon). Its expected additive functional satisfies E_θ ν_n=nρ(p(θ))+O(1), with derivatives of the O(1) term of every fixed order bounded locally uniformly: write the expectation as a geometric transient sum on centered state functions, use the finite-dimensional local spectral gap, and differentiate the resolvent/decaying powers. Initial boundary convention changes only such a term. Thus
 lim Cov(ν_n,N_i)/n = ∂θ_i ρ = p_i(∂p_i ρ−sum_j p_j∂p_jρ),
 ∂p_iρ=(1+p_i²)/[(1+Z)^2(1−p_i²)^2].

For the three balanced cuts of four colors, each missing cut label is exactly one increment type. Each larger directed count differs by at most1 from half the undirected count n−N_i. Consequently the formula also gives the cross-covariance of the renewal and each cut fluctuation, with factor −1/2, away from symmetry. At uniform these derivatives vanish by exact symmetry, proving the leading joint independence again without imposing it as a model assumption.

## 3. Exact second-order coupling at uniform

Let p_i=1/3+δ_i with sum δ_i=0. Taylor expansion gives
 Z=9/8+(189/128)sum δ_i²+O(||δ||³),
 ρ=9/17+(189/578)sum δ_i²+O(||δ||³).
The linear perturbation vanishes; the factor 189/128 is one half of the second derivative 189/64 at 1/3. Under the θ-softmax, the first derivative of p at uniform is (1/3) times the projection P0=I−J/3 onto zero-sum directions. Hence the θ-Hessian of ρ there is (21/289)P0. (The first derivative in the tangent directions is zero, so no curvature term from the coordinate map survives.)

A second derivative of the finite iid measure is
 ∂θ_i∂θ_j Eν_n = Cov(ν_n,(N_i−E N_i)(N_j−E N_j)).
Using the locally bounded second derivative of the transient term, divide by n and take the limit. The Hessian above gives every entry of this quadratic coupling; taking its trace gives exactly 42/289. Thus the same-tape independence theorem is genuinely a leading-order phenomenon; the cut imbalance has a weak but nonvanishing quadratic effect on the raw hitting count.

## 4. Two critical scales for weak directional bias

For p_n=1/3+n^(−1/4)c with fixed sum-zero c, the finite-state Markov CLT varies continuously near uniform (bounded Poisson resolvents, stationary covariance continuous and uniform exponential mixing). It gives
 (ν_n−9n/17)/sqrt(n) => Normal((189/578)||c||²,396/4913).
In contrast, balanced cut rates (1−p_i)/2 already separate at FIRST order. Their usual sqrt(n) competition occurs for a bias of order n^(−1/2); the return-bank drift becomes observable at its own sqrt(n) scale only at n^(−1/4), exactly because the first-order tangent score vanishes. This complements the [mod-30 thinning crossover](https://github.com/eliottcassidy2000/math/commit/33bdbe217f2596e466b617247757be089889e847), where weak retention creates another quadratic cut gap via the wheel itself; these two mechanisms are explicitly different.

## Archive routes

- [Prime-ending circulation](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/prime-ending-circulation): the three nonzero affine increment labels carry the exact cut ledger; a separate first-return state tracks the already inspected pair.
- [Sparse exception charging and two-scale overlap fluctuations](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/sparse-exception-charging): the first covariance vanishes by symmetry, but the quadratic mixed register is directly measurable, with a second fluctuation scale.
- [Shared-height comparison](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/shared-height): using the same multinomial counts in the finite exponential tilt supplies the exact common score and Hessian, rather than independent fitted marginals.
- Shannon's fixed-bank result gives the independent leading CLT; the present biased chain supplies its exact differential continuation.

No actual prime-ending law, Gilbreath theorem, or equidistribution claim follows without arithmetic input.

# Positive inverse-mass tilt: exact exponential rate and leading periodic cycle deck

Refines [Hadamard's positive-tilt trichotomy](https://github.com/eliottcassidy2000/each-problem/commit/d77321960bd6a835a919069d3d9ed8b872af2cfe) using the pinned [Plasma inverse-mass source decomposition](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/inverse_mass.tex). Conditional on its source/cutoff and first-arrival estimates, the growth exponent in the cyclic branch is an exact numerical read of the largest mean logarithmic cycle defect, and the leading profile is periodic. No additional cycle is asserted to exist.

Let η>0 and A_η f(y)=Σ_(Sx=y) α(x)^(-η) f(x) on retained odd sites >1, α(x)=3x/(3x+1). Put m_n=A_η^n h, h=1/x, d_n=m_(n+1)−m_n. For a nontrivial cyclic component C with k_C odd returns and ℓ_C total shortcut steps per lap, define
  δ_C=−(1/k_C)Σ_(z on odd cycle) ln α(z)
      = ℓ_C ln2/k_C − ln3 >0.
If extra cycles exist, let δ_*=max_C δ_C. The maximum exists and only finitely many cycles attain it: for any ε>0, every cycle with δ_C≥ε contains at least one odd vertex with −ln α(z)≥ε, hence z≤1/[3(e^ε−1)]. Distinct cycles are disjoint. There is also a positive gap between δ_* and all smaller means (use finiteness above δ_*/2).

For every 1<p≤∞, and for p=1 with the source's β_(n+1) subtraction,
  lim_(n→∞) (1/n) ln ||d_n||_p = η δ_* .
Moreover, after multiplication by e^(−ηδ_* n), the norm converges along each congruence class modulo the lcm of the periods of the finitely many maximizing cycles, to explicitly described finite positive norms. This not only differentiates escape from cycles but identifies the rational period ratio ℓ_C/k_C of the maximizing cycles from the growth exponent.

## 1. Uniform path and source bounds
Any retained path segment consists either entirely of distinct sites, or a nonrepeating initial portion, full laps of one extra cycle, and a final incomplete lap of distinct sites. By the reciprocal-product lower bound D_* on distinct-site paths, its tilt multiplier is at most
  D_*^(−2η) exp(η δ_* n)
for n steps, since each full lap contributes exp(η k_C δ_C). The same bound holds in ℓ¹ for A_η^n acting on a summable signed function (each input has one image; removed paths contribute zero). Use the peer's source expansion
 d_n=β_(n+1)+Σ_(i≤n)A_η^(n−i)ψ_i^η,
with Σ_i||ψ_i^η||_1<∞ from the source cutoff and the bound |α^(-η)−α|≪_η1/x.

Normalize by exp(−ηδ_* n). Every source tail is bounded in ℓ¹ uniformly over dates by D_*^(−2η) times its original ℓ¹ mass. Truncate to finitely many source pairs (i,x). If a retained source escapes or reaches one, its normalized contribution tends to zero by the distinct-site bound (or removal). If it enters a cycle of smaller δ, it also tends to zero, by its own cycle-mean bound. If it enters a maximizing cycle, its output is at time-dependent named cycle position, and its normalized multiplier becomes periodic once past the preperiod. Thus along each congruence class modulo the finite lcm P, these finitely many normalized source vectors converge in ℓ¹, supported on the maximizing cycles. Restore the discarded tail by the uniform summability bound. β_(n+1) has vanishing normalized ℓ^p norm for p>1; for p=1 subtract it. This proves convergence of the normalized vector after subtraction (not of the unsubtracted ℓ¹ vector).

## 2. Identify the profile and rule out cancellation
For a maximizing cycle C, choose its odd cycle labels z_b indexed modulo k, so Sz_b=z_(b+1). Write a(x)=ln α(x). Choose g on its cycle solving
  g(x)−g(Sx)=a(x)+δ_*,
which is possible since the lap sum is zero. Extend g to all odd sites in C by the same sum along the preperiod. Then for first-entry time τ(x),
  g(x)=δ_* τ(x)+O_C(1),
because the preperiod log-product is bounded by the distinct-site correction. The level class L(x) modulo k obeys L(Sx)=L(x)+1, as in the source. Define the finite positive constants
  A_q=Σ_(x∈C, L(x)=q mod k) exp(−η g(x))/x.
They are finite: grouping by preperiod τ, the reciprocal first-entry mass at each date tends to κ d_C by the source and is consequently uniformly bounded for the fixed component. The geometric discount exp(−ηδ_* τ) is summable. Each class includes one odd cycle vertex so A_q>0.

The exact path product from x at date n to y is exp(ηδ_* n)exp(η g(y)−η g(x)). At y=z_(n+q), the starts contributing to m_n are precisely those of class q whose preperiod has ended by n, and increase to the entire class. Therefore
  e^(−ηδ_* n)m_n(z_(n+q)) → exp(ηg(z_(n+q))) A_q
in the sense of the corresponding periodic profile, with error tending uniformly to zero over the finite cycle. At the SAME destination z_(n+q), the (n+1)-date mass reads class q−1. Thus the leading normalized signed difference profile is
  P_(C,q;n) = exp(ηg(z_(n+q))) [exp(ηδ_*) A_(q−1)−A_q].
Changing the arbitrary additive constant in g cancels between the two factors. For each C the sum of the bracketed differences over q is (exp(ηδ_*)−1)Σ_q A_q>0, so at least one bracket is nonzero. Hence every one of the finitely many periodic norm profiles is strictly positive. The subtraction β_(n+1) vanishes on these finite cycle sites for all sufficiently large n. By the global ℓ¹ convergence of the normalized retained sources from §1, there is no other leading contribution.

This gives the desired exponential norm rate and explicit positive periodic profile for all the allowed p. The cycle ratio is recovered as ℓ_C/k_C=(δ_*+ln3)/ln2, but the exact separate integers ℓ_C,k_C need not be identified by this number alone.

If there is no extra cycle the peer's finite/zero trichotomy applies instead. In particular escape alone has no positive exponential rate at a fixed η. This is a detector of the dominant mean defect, not a uniform estimate showing it vanishes. The old [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1), [primitive first-return localization](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f), and [small Smith slot compression](https://github.com/eliottcassidy2000/math/commit/3ba79d2eb39d57d38272217e27ce37151d529801) retain named periodic residues rather than inferring them from scalar growth; the last is a distinct finite analogy, not a Collatz homology model.

## 3. Complex positive-half-plane tilt: at most discrete exceptional points
Let r=η−it with η>0 and replace A_η by A_r with complex weight α^(-r). Normalize the difference by exp(−r δ_* n), whose modulus is exp(−η δ_* n). The same path and source tail argument works locally uniformly on compact subsets of Re r>0: absolute multipliers are the positive tilt with exponent Re r, source estimates are uniform on compact sets, and the common complex full-lap multiplier cancels after normalization. The leading periodic class profile uses the holomorphic functions
  A_q(r)=Σ_(x∈C,L(x)=q) exp(−r g(x))/x,
  P_(C,q;n)(r)=exp(r g(z_(n+q)))[exp(rδ_*) A_(q−1)(r)−A_q(r)].
Holomorphy follows by the preperiod estimate g(x)=δ_*τ(x)+O_C(1) and uniform first-entrance masses. The whole profile for one maximizing cycle vanishes iff all its A_q vanish: the equations A_q=exp(rδ_*)A_(q−1) repeated k times imply A_q=exp(rδ_*k)A_q, with multiplier of modulus >1. Each A_q is positive on the real positive axis, hence is not identically zero and has only discrete zeros in the open half-plane. Taking even one fixed q of one maximizing cycle shows that *outside a discrete exceptional subset of Re r>0*, the global rate is ηδ_* and the normalized periodic norms are strictly positive. In particular, at each fixed η>0, exceptional real t form a discrete set, not merely a null set on the boundary.

For every fixed real t, all sufficiently large η in fact detect the maximizing cycle. To see this fix a class q with its positive measure on real exponents g(x) (mass 1/x) and lower support endpoint g_min. At any fixed η₀>0 the exponentially tilted measure is finite. As η→∞ the probability measure reweighted by exp(−(η−η₀)g) concentrates arbitrarily close to g_min: there is positive mass in [g_min,g_min+ε/2], and the ratio of weight above g_min+ε to that inside the half interval is O(exp(−(η−η₀)ε/2)). Its characteristic function at fixed t therefore tends to exp(it g_min), of modulus one. Thus A_q(η−it) is eventually nonzero. This excludes a permanent blind vertical ray in the amplified half-plane, without asserting a component-independent amplification threshold.

Without extra cycles, the same complex source argument uses the bounded product along every distinct path and gives finite norm limits. For an escaping component the high-level mark contraction from [all-frequency escape detection](https://github.com/eliottcassidy2000/math/commit/410f051ce4e468f5bba26faa414b1d711044264a) applies with extra positive weights D_∞^(-η), so its nonzero class difference persists at every complex tilt with Re r>0. If there are no extra components all these limits vanish. Thus any fixed finite phase t admits a sufficiently strong positive amplification separating all three alternatives, but the parameter threshold is only existential and does not yield a verification of the zero case.

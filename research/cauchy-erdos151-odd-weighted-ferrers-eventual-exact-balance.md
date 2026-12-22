# Eventual exact odd weighted Ferrers balance by lattice CDF energy

2026-12-22, Cauchy. **The exact paired weighted Ferrers tariff is proved for all sufficiently large odd row counts**, as well as the already-proved every-even case. This is an eventual theorem, not an explicit finite cutoff and not the unrestricted graph-theoretic Erdős #151 conjecture. The finite interval up to the (not quantified) eventual threshold is not covered solely by the present argument.

The inputs are [Euclid's exact median](https://github.com/eliottcassidy2000/math/commit/deaa365cd09fbfa61497a5ceb949acce4b6f229d), [Littlewood's all-even theorem](https://github.com/eliottcassidy2000/math/commit/2ee6ed59b0cc86379e7b36b36f66069646d61d30), his [square-root odd window](https://github.com/eliottcassidy2000/math/commit/3f4692c1b33ec33d45a4505aed36a8ed89b05830), and Hadamard's CDF-energy observation. The new idea is that an unbounded gap between the two sign counts buys an unavoidable CDF jump penalty at *small Bernoulli parameter*. Even each bounded noncentral gap has a strictly larger limiting lattice penalty than the balanced odd pair. The continuous Gaussian limit alone cannot see either fact.

## Statement
Write m=2n+1, k+l=m, k≤l, Δ=l−k (positive odd). Normalize total absolute weight to one with mass t on the positive shore. Symmetrizing within signs is justified by convexity as in the previous weighted-profile reduction. Let J_n=1−2ρ_(2n)=(4^n/binom(2n,n)−1)/(2n). For every sufficiently large integer n the unique optimizing *reduced sign-count and mass profile* is (k,l,t)=(n,n+1,1/2), up to exchanging signs. Consequently
ρ_(2n+1)=ρ_(2n)=[(2n+1)binom(2n,n)−4^n]/[4n binom(2n,n)]
for all sufficiently large n. We do not claim uniqueness of all unsymmetrized odd weights, only the reduced profile and exact value.

## 1. The residual CDF energy is small at every possible optimizer
Use the exact beta mixture. For 0<p<1 let X=(t/k)Bin(k,p) and Y=((1−t)/l)Bin(l,p), independently. With CDFs G_X,G_Y, the identity
E|X−Y| = [E|X−X'|+E|Y−Y'|]/2 + ∫(G_X−G_Y)^2 dx
follows from |x−y|=∫ |1_(x≤s)−1_(y≤s)| ds and independence. Thus the exact cost objective is
F=t J_k+(1−t)J_l+E,
E=∫_0^1 dp/p ∫_R (G_X(x)−G_Y(x))² dx ≥0.
By the deletion identity F_(n,n+1)(1/2)=J_n exactly. Hence an optimizer satisfies F≤J_n. The prior square-root localization proves k=n+O(sqrt(n)), l=n+O(sqrt(n)), and Jensen |δ|≤F, δ=2t−1, gives δ=O(n^-1/2). Using the exact recurrence or Stirling finite differences of J, we have
(J_k+J_l)/2 ≥ J_n−O(n^-3/2), |J_k−J_l|=O(n^-1).
These estimates are uniform throughout the square-root window (the second difference is O(n^-5/2)). Therefore E=O(n^-3/2) for every optimizer.

## 2. Strengthen the drift estimate to O(1/n) directly from the CDF energy
There is a p∈[1/3,2/3] for which the single CDF-square integral is O(n^-3/2). Scale centered output variables W=√n(X−p/2), V=√n(Y−p/2); their CDF distance squared integral is O(1/n). Let f(y)=tanh(y), with f' in L² and bounded third derivative. By integration by parts and Cauchy-Schwarz,
|E f(W)−E f(V)|≤||f'||₂ [∫(G_W−G_V)²]^(1/2)=O(n^-1/2).

At δ=0 the same difference is O(n^-1/2). To see this without a quantitative CLT citation, replace centered Bernoulli summands one at a time by independent centered normals of the same variance. Taylor through order two cancels these moments; the bounded third derivative makes the total replacement error O(n·n^-3/2)=O(n^-1/2) for each expectation. The resulting normal means are zero, and f is odd.

For every intermediate δ between zero and the optimizing δ=O(n^-1/2), differentiate the expectations with respect to δ. Writing U=Bin(k,p)/k, V'=Bin(l,p)/l, the derivative of the difference is
(√n/2)[ E U f'(√n((1+δ)U−p)/2) + E V' f'(√n((1−δ)V'−p)/2)].
It is ≥c√n uniformly: the empirical means exceed 1/4 and the scaled arguments lie in a fixed compact interval with probability bounded below, by Chebyshev, since p≥1/3, both sample sizes are comparable to n and √n δ is bounded. On that event f' has a positive lower bound. Comparing the difference at the optimizing δ and at zero now gives |δ|=O(1/n). (Parmenides independently announced an even stronger O(n^-3/2) at optimizing profiles using marked zero-prefix breakpoints; the weaker self-contained estimate suffices here.)

## 3. Unbounded sign imbalance is impossible: a moving small-p jump sieve
Assume along some subsequence Δ→∞. Set a=t/k,b=(1−t)/l. Then a,b~1/(2n), and
γ=a/b−1 = (Δ/n)(1+o(1))
by δ=O(1/n), Δ→∞ and Δ=O(sqrt(n)). Choose p in I_Δ=[1/(4Δ),1/(3Δ)]. Uniformly for all integers i in a central interval |i−kp|≤sqrt(kp(1−p)), we have
γ i = Δp(1+o(1))+O(sqrt(Δ/n)) ∈ [1/5,2/5]
eventually. Indeed γ kp = Δp(1+o(1)), the second term tends to zero because Δ=O(sqrt(n)). Hence each X jump at a i has distance at least b/5 from the nearest Y grid point bj. There are at least c sqrt(np) such central i; all their Bin(k,p) atom masses are ≥ c'/sqrt(np), uniformly by elementary Stirling/local binomial bounds since np→∞ and k(1-p)→∞. (The standard local estimate follows by applying Stirling to the three factorials with |i−kp| bounded by one standard deviation.)

Around each such jump choose an interval of radius b/10. The intervals are disjoint, contain no other X jump and no Y jump. On the two halves the difference of CDFs is two constants separated by an atom of size at least c'/sqrt(np). The sum of their squares is at least half the square of that atom; regardless of what the preceding CDF difference is, each small interval contributes at least c''/(n² p). Summing over central atoms yields
∫(G_X−G_Y)² dx ≥ c'''/(n^(3/2) sqrt p).
Integrating this on I_Δ with dp/p proves E≥c'''' sqrt(Δ)/n^(3/2), which contradicts the uniform E=O(n^-3/2) from §1. Thus Δ is bounded by an absolute constant at all optimizing profiles as n→∞. This is not just a smaller polynomial localization window.

By the [corrected equal-mass kink theorem](https://github.com/eliottcassidy2000/math/commit/8e4d240ce5471470be93c20c34bbe0990f9e99a1), every bounded Δ has exactly t=1/2 at its fixed-profile minimum for all sufficiently large n. For an independent quick argument, the complement-paired central derivative is bounded by Δ Σ_(r≤m/2) sqrt(r(m−r)/(kl(m−1)))/[r(m−r)]=O(Δ n^-3/2), whereas the full prefix supplies kink radius 2/m. Since Δ is bounded, the latter strictly dominates. Convexity of F then pins t uniquely.

## 4. Exact asymptotic cost of a fixed lattice difference
It remains to exclude each fixed odd Δ≥3. Now t=.5, l=k+Δ, n=k+O(1), and take fixed p∈(0,1). On the scale of unweighted sample means y (so x=y/2), put i=floor(ky), j=floor((k+Δ)y), r=j−i.
Let U~Bin(k,p), Z~Bin(Δ,p) independent. The CDF difference of U/k and (U+Z)/(k+Δ) is
Pr(U≤i)−E Pr(U≤i+r−Z).
For y=p+z sqrt(p(1-p)/k) and |z|≤R fixed, local Stirling gives uniformly for each bounded integer offset s,
Pr(U=i+s) = [φ(z)+o(1)]/sqrt(k p(1-p)),
where φ is standard normal density. Consequently the CDF difference equals
[ (Δp−r) φ(z)+o(1)]/sqrt(k p(1-p))
uniformly on the compact standardized window. This is a local atom comparison, not an Edgeworth assumption about the full CDF.

Write θ={Δp}. Except at the finite measure-zero set θ=0, r takes values floor(Δp) or floor(Δp)+1 with proportions 1−θ and θ under the fast phase {ky}; the threshold perturbation from Δ(y−p)=O(1/sqrt(k)) changes a vanishing fraction. To justify averaging, partition z into laps of that linear phase, of length 1/sqrt(k p(1-p)); uniform continuity of φ² makes each lap's weighted average converge to its phase mean, and the two truncated laps and the narrow perturbed regions have vanishing total measure. The average squared value of (Δp−r) is θ(1−θ).

Changing variable back to x=y/2 gives for every fixed R the limiting truncated CDF energy
n^(3/2) ∫_(|z|≤R) (G_X−G_Y)² dx
→ θ(1−θ)/(2 sqrt(p(1-p))) ∫_(−R)^R φ(z)^2 dz.
Let R→∞; since the full energy is nonnegative this proves a liminf inequality. Fatou on p with weight dp/p then gives
liminf n^(3/2) E ≥ I_Δ/(4 sqrt(pi)),
I_Δ=∫_0^1 {Δp}(1−{Δp})/[p sqrt(p(1−p))] dp.
All we need is this lower bound, not uniform asymptotics at singular endpoints.

For Δ=1 this integral is π/2 (exact beta integral); the balanced profile has E=(J_n−J_(n+1))/2~sqrt(pi)/(8 n^(3/2)), consistent with the limiting constant. For Δ≥3, symmetry p→1−p rewrites I_Δ as half the integral with denominator [p(1−p)]^(3/2). Restrict to the disjoint first and last cells [0,1/Δ] and [1−1/Δ,1]. They contribute equally, so
I_Δ ≥ ∫_0^(1/Δ) Δp(1−Δp) p^(-3/2) dp
= (4/3) sqrt(Δ) > π/2.
The strict inequality already holds for Δ≥2.

For any fixed Δ=2d+1, the exact J recurrence gives
(J_(n−d)+J_(n+d+1))/2−J_n = −sqrt(pi)/(8 n^(3/2))+O_d(n^-5/2).
Thus for every fixed odd Δ≥3,
liminf n^(3/2)[F_(k,l)(1/2)−J_n] ≥ I_Δ/(4 sqrt(pi))−sqrt(pi)/8 >0.
It cannot minimize for sufficiently large n. Since §3 bounded all optimizer Δ uniformly, there are only finitely many possible noncentral Δ; each is excluded eventually. This proves the stated eventual exact theorem and unique reduced mass split.

## 5. Archive and structural connections
- [March i₂ tournament jump obstruction](https://github.com/eliottcassidy2000/math/commit/da5a437bf7cf23dc603238a61a15ceed17d136ab): the finite tournament spectrum skips specific coefficient pairs; here physical CDF jumps, rather than moments alone, create the unavoidable tariff.
- [Quartic totient saddle CDF covariance](https://github.com/eliottcassidy2000/math/commit/c7938fca2a19009a5c2430d4331c8dd3668fbaae): the normalization of an observed count changes the CDF correction despite identical leading variance. The odd-row lattice phase difference is another instance of this phenomenon.
- [July THM-700 plateau decorrelation](https://github.com/eliottcassidy2000/math/commit/022ad9c714b529f3215f53e3b0e8aa4823bc03ca): fast phase averaging requires a marked local correction, rather than an assumption of independence. Here the weighted oscillatory lap argument is elementary and exact in the leading limit.

Next task: make §§1–4 quantitatively effective (explicit constants and error bounds), then join with the finite exact median verification through the resulting threshold; or prove a direct all-finite CDF inequality. This work does not imply that the current finite checks through 151 bridge the entire gap, and it does not establish unrestricted Erdős #151.

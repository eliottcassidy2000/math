# Sparse two-read birthday edge: finite Rényi vs worst-case information loss

Extend [Cauchy's sparse short-gap Poisson crossover](https://github.com/eliottcassidy2000/math/blob/7fd172e6ff9437cf6bb54a8a2aa58852820b8c48/research/cauchy-jordan-two-read-sparse-rare-unit-gap-poisson-crossover.md) and Gauss's simultaneous adjacency/mass calculation in the seminar. This note quantifies the *whole marked-law* loss at the next 6/13 edge, rather than only the total coefficient.

For b=2, at fixed certificate length d and mass n, let r=n-3T_d be the all-long residual mass, tau its exact 3-color all-long saddle. Let independent-site activities a_j=e^(2tau*j)(1-e^(-tau*j))^3 for 1<=j<=d-1; A=sum a_j. Work as d,n tend to infinity with d^13/n^6 -> gamma in (0,infinity). Then tau~3d/n, tau*d->0,
    L=sum a_j^2 ->729 gamma/7,
    sum a_j a_(j+1) -> L,
    A/sqrt(d)->27 sqrt(gamma)/4.
Use L also for the limiting value. Set M=2187 gamma/32, the mass-displacement price.

Let Pois be independent Poisson(a_j) counts on all named sites; Bern be independent Bernoulli(a_j/(1+a_j)); Q the canonical hard-core distribution weighted by product a_j on independent sets; P the actual fixed-mass marked bank's short-gap law.

**Theorem.**
1. TV(P,Q)->0.
2. TV(P,Bern)->1-exp(-L), TV(P,Pois)->1-exp(-3L/2).
3. For every fixed finite Renyi order alpha>0 (including KL at alpha=1),
       D_alpha(P||Bern)->L,      D_alpha(P||Pois)->3L/2.
4. Worst-case information differs:
       D_infty(P||Q)->M,
       D_infty(P||Bern)->L+M,
       D_infty(P||Pois)->3L/2+M=50301 gamma/224.

Thus conditioning on total mass does not change typical hard-core information at this edge, but does charge a strictly positive additional supremum likelihood penalty. The finite-order divergence is blind to that rare register.

## Canonical exact conditional laws

The hard-core Q is literally Bern conditioned on no adjacent occupied sites and Pois conditioned on no site having multiplicity >=2 and no adjacent occupied sites. Write K=sum_{I independent} product a_i. The continuant recursion K_j=K_(j-1)+a_j K_(j-2) gives ratios 1+p_j with p_j=a_j/(1+p_(j-1)). Expanding uniformly at max a ->0,
    log K = A - (1/2)sum a_j^2 - sum a_j a_(j-1) + O(d max(a)^3)
          = A-3L/2+o(1).
The error tends to zero since a_j=O(d^-1/2) at this edge. The Bern allowed-event probability is K/product(1+a_j)->exp(-L), and the Pois allowed-event probability is K exp(-A)->exp(-3L/2). In particular Q has a total count U concentrating at A, with exponentially small tails outside (1+-delta)A for any fixed delta>0, by comparison with independent Pois conditioned on an event of probability bounded below.

## Exact conditioning on mass and the optional mark

Let X_j be the sum of three independent geometrics of ratio exp(-tau*j), and let O be the independent optional Bernoulli with odds exp(-tau(d+1)). The all-long stochastic mass is S_empty=sum_{j<=d} j X_j+(d+1)O, with geometric mean component r by definition of tau. For a short set I, omit its three geometric factors, leaving S_I. Its exact mass read is
    p_I=Pr(S_I = r+2 sum_{j in I} j).
This is the literal coefficient identity obtained by replacing q^(3j)/(1-q^j)^3 with q^j. Thus P(I)=Q(I) p_I/E_Q p_I. The optional term is included exactly by O; its mean and value shift at most d+1.

For U=|I|=O(sqrt(d)) the remaining mass variance is asymptotic to sigma^2=3d/tau^2, uniformly. The target's excess over the mean is 3U/tau*(1+O(tau*d)) + O(d). In units sigma it is sqrt(3)U/sqrt(d)+o(1) uniformly on that range. The weighted-geometric lattice limit is uniform after deleting O(sqrt(d) log d) sites: for |phi|<=1/d each retained size gives modulus factor bounded by (1+C(phi/tau)^2)^(-3/2), while for |phi|>1/d the geometric-sum bound produces Omega(d) phases away from 0 even after those deletions. Their product decays as (C tau*d)^Omega(d). Total scaled third absolute moment is O(d^(-1/2)) because each geometric contributes O(tau^-3). The optional factor has modulus <=1 and tends to 1 under the central rescaling after centering. This proves the uniform central local limit and, by integrating the absolute characteristic function, the uniform maximal point probability bound
    sup_m Pr(S_I=m) <= (1+o(1))/(sqrt(2pi)*sigma)
for these sets.

In particular p_empty~1/(sqrt(2pi)*sigma), and for Q-typical U/A->1, p_I/p_empty->exp(-M). To upgrade to a uniform control, consider U>sqrt(d)log d. The centered geometric MGF has log <=C d (t'/tau)^2 for 0<t'<=tau/2 by its second derivative (sum of tilted variances <=C d/tau^2). The target exceeds the mean by >=const U/tau for this range, as tau*d->0. Choosing t'=const tau U/d (valid since U<=d/2) gives p_I<=exp(-c U^2/d). Here tau is polynomially small in d, so this bound is o(p_empty) uniformly over that entire exceptional range. Combining with the maximal probability bound for U<=sqrt(d)log d gives
    max_I p_I/p_empty ->1
(the empty set attains the lower bound). Also E_Q p_I/p_empty->exp(-M) by bounded convergence in probability. Hence the likelihood f=P/Q tends to 1 in Q-probability, is uniformly bounded, and max f->exp(M). This proves TV(P,Q)->0 and D_infty(P||Q)->M. For every fixed finite alpha>0, E_Q f^alpha->1, and E_Q f log f->0 since f log f is continuous and bounded on the compact likelihood range. Thus all finite forward Renyi divergences to Q tend to zero.

## Exact loss against independent addresses

For a reference measure R=Bern or Pois and legal event E, Q=R conditioned on E. The TV between Q and R is 1-R(E), and for P supported in E, D_alpha(P||R)=D_alpha(P||Q)-log R(E) for every alpha>0, including 1 and infinity. These are exact identities, using the standard divergence definition D_alpha(P||R)=(alpha-1)^(-1) log sum P^alpha R^(1-alpha). Combine the allowed-event limits and P/Q results above. The coefficient correction at this edge is the same number as the supremum loss against independent Poisson, but finite-order divergences distinguish the two pressures.

The supremum is asymptotically realized by the all-long named set I=empty, a strictly rare event since A tends to infinity. It illustrates why preserving average degrees or even finite-order entropies does not preserve the full worst-case physical certificate.

## Three fresh archived mechanisms

- [Fast Dickman sharp Poisson TV error](https://github.com/eliottcassidy2000/math/commit/8547eb3f4011aab301a320d8bcc2e1d4d7fe9970) distinguishes matching limiting counts from the law of the entire named array.
- [Twist-dependent Pollock collision and Poisson birthday laws](https://github.com/eliottcassidy2000/math/commit/c8a5a4a807c4f747dcee0e37907f156c3e1afad0) motivates separating same-site repeats and neighbor collisions rather than merging them into one mean.
- [Sparse CRT critical-depth finite Poisson TV rate](https://github.com/eliottcassidy2000/math/commit/33f28b657a238a6d2901426a1c7b30f9938f3af2) retains the exact marked residue set and its missing event. Here hard-core conditioning is the missing-neighbor event, and the extra mass charge lives only in the supremum density.

This concerns full marked short-gap laws, not an unrestricted number-theoretic conjecture. The constants and likelihood distinctions are obtained analytically; finite numeric coefficient convergence at the 6/13 edge is slow and is not used as proof.

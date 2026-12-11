# Separated activation removes the bundle-entropy requirement in Erdős #25

**Proved: almost-sure natural or logarithmic density for appropriately separated finite bundles with summable weak maximal charges.** There is a primitive example covered by the theorem for which **every** admissible regrouping has divergent periodic-envelope entropy. This builds on [Riemann's joint activated maximal inequality](riemann_erdos25_joint_activated_bundle_maximal_20261211.md); it does not settle unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

Use the partial-translation model: for split prime sets F and R, write each distinct modulus m=ab. Fix any residue on its F part a, and translate all prescribed R residues on b by one common Haar variable z on G_R. Each rule activates only for n>=m. The ambient untranslated Haar footprint is beta.

Partition the rules into finite stages j with strictly increasing least moduli H_j tending to infinity. Let Q_i be the lcm of *all* moduli through stage i, Q_0=1. For each stage choose a frozen ambient period A_j divisible by all its frozen moduli, and a measurable envelope in Z/A_j × G_R containing the projected atoms assigned to this stage by the least-modulus rule. One may instead take the full stage footprint. Write w_j for the product Haar width of the envelope and
```
 delta_j = w_j A_j / min(A_j,H_j).
```
For natural density assume Q_(j−1)=o(H_j). For logarithmic density it suffices that log Q_(j−1)=o(log H_j). Under either separation hypothesis, if sum_j delta_j < infinity, then the activated killed set has the indicated density beta almost surely.

## Why only the weak charge is needed

Let M_j(z) be the supremum over integer X>=1 of the normalized natural count of first hits in stage j up to X. Riemann's product-space maximal inequality gives Pr(M_j>t)<=min(1,delta_j/t). The crucial step there is to move the starting residue through the first min(A_j,H_j) points: a large count in the fixed starting fiber forces the same maximal excursion at each such start, since no stage-j hit predates H_j. We use only that weak bound, not its L log L integral. For each fixed t>0, Borel–Cantelli makes M_j>t a finite occurrence, so M_j→0 almost surely. No independence is needed.

Consider H_j<=X<H_(j+1). Stages later than j have not started. The activated union of all stages before j is periodic up to a finite initial segment and has period Q_(j−1) after activation. Its untranslated Haar footprint beta_(<j) is the same after translating by z, and tends to beta. For natural counts, the normalized discrepancy and initialization error are O(Q_(j−1)/X), uniformly in z. For harmonic counts divided by H_X=sum_(n<=X)1/n, they are O((1+log Q_(j−1))/log X): charge the initial segment through Q_(j−1) trivially and apply summation by parts above it using discrepancy at most Q_(j−1). The prefix therefore tends to beta under the respective separation hypotheses.

Any additional kill not already counted in the earlier activated union has its earliest active rule in stage j. Its normalized natural contribution is at most M_j. Its harmonic contribution is O(M_j) by partial summation of counts bounded by M_j X at every cutoff. Both vanish in the pertinent regime.

The same reasoning allows bounded overlap of immature stages. More precisely, use some k_j→infinity with k_j<j and replace Q_(j−1) in the separation condition by Q_(k_j). If j−k_j is bounded, the contributions of all still-immature stages tend to zero. With unbounded overlap a sufficient replacement is to find t_i>0 such that sum_i delta_i/t_i < infinity and sum_(k_j<i<=j)t_i→0: Borel–Cantelli applies at those thresholds and there are no eventually relevant early exceptions.

## A primitive example that defeats every periodic-entropy regrouping

Take F={2} and R all odd primes. Choose disjoint 3-adic cylinders C_j of widths p_j with p_j comparable to 1/((j+2)log²(j+2)), with a small enough constant that sum p_j<1/2. This is possible by taking p_j to be powers of 1/3 just below a small constant times that expression, in nonincreasing order; at each chosen depth the previously occupied fraction is <1/2. Then sum p_j is finite while sum p_j log(1/p_j) diverges.

In stage j use exactly one frozen depth, with period A_j=2^(k_j). Use every frozen residue c mod A_j. For each c choose a distinct finite pool of unused odd primes q other than 3, with sum 1/q>=1. Write e_j for the depth of C_j. A rule in that row and pool has modulus A_j 3^(e_j) q, frozen residue c, and R residues specifying C_j and 0 mod q. All these primes are private to their rules, so the whole modulus family is primitive. Each stage footprint beta_j is between (1−e^(−1))p_j and p_j, and different stages have disjoint footprints. The full frozen quotient times C_j is an envelope of width p_j. The pools can be chosen arbitrarily far out, so first choose A_j and then choose all the primes so that H_j>=A_j and Q_(j−1)/H_j→0. The theorem applies with delta_j=p_j.

For strictness, also choose the powers A_j increasing fast enough that, for j>=2,
```
 A_j / L_(j−1) >= log(1/p_j),
```
where L_(j−1) is the largest single modulus in all stages before j. This constraint concerns already chosen moduli and is compatible with the separation constraint on the next H_j.

Consider any regrouping of the rules into bundles B with a frozen period A_B divisible by their frozen moduli and any valid first-hit envelope of width w_B as in the joint inequality. Let beta_(B,j) be the ambient Haar mass of first hits assigned to its rules from stage j, and beta_B the sum of these masses. Thus w_B>=beta_B. Every bundle has finite maximum stage k since A_j increases unboundedly. Set delta_B=w_B A_B/min(A_B,H_B) and Phi(u)=u(1+log(1/u)) on 0<u<1, extended by 0 at 0 and 1 for u>=1.

- If B lies in a single stage j, beta_B<=p_j, and Phi(delta_B)>=beta_B log(1/p_j).
- If B spans more than one stage with latest stage k, then H_B<=L_(k−1) and A_B>=A_k. Thus delta_B>=beta_B log(1/p_k)>=sum_j beta_(B,j) log(1/p_j). If delta_B<1, Phi(delta_B) is at least this sum.

If the sum of Phi(delta_B) were finite then there would be only finitely many bundles with delta_B>=1. Each such bundle meets only finitely many stages, so deleting their contributions cannot remove the divergence of
```
 sum_B sum_j beta_(B,j) log(1/p_j) = sum_j beta_j log(1/p_j).
```
Every other contribution is bounded by Phi(delta_B), a contradiction. This shows why simply regluing into a better periodic decomposition cannot always recover the entropy proof. The weak estimate is enough here because the excursions occupy separated activation eras, not because the marginal entropy was secretly finite.

What remains is a replacement for this separation when arbitrarily many material stages can peak in the same range. Neither the example nor the theorem yields a counterexample to logarithmic density.

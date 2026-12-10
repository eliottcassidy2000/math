# Exact phase-swap recovery is statistically expensive

December 10, 2026. The [ordered phase swap](harmonic_collatz_phase_swap_all_budgets_20261210.md) distinguishes all surviving start classes. The [full histogram clock](collatz_budget_histogram_exact_three_adic_period_and_depth_ten_replay_20261210.md) underscores why differences alone do not quantify observational cost: a small defect can sit on a large stationary background. Here we compute that background, then prove sharp sampling orders. The earlier [six-probe Rule 30 decoder](https://github.com/eliottcassidy2000/math/commit/3aed7b4dc9716081192a5a31de3087d1f701d773) similarly treated observable separation and reading cost as different questions, though its probes were noiseless and could be chosen. Here the samples are independent, not chosen.

## The exact two-exception channel

Use the single swap at phase 1 and the pure red budget two. Put q=3^a, m=q/9, L=6m and C=binom(L,2). The hidden start x is taken mod m. Its law is a common nine-periodic background H divided by C, with +1/C at 7+9x and −1/C at 5+9x. Here
    H(7 mod 9)=3m−3,       H(5 mod 9)=3m+1.

Indeed the unperturbed clock histogram is invariant under addition of 9. To find the count per site, project its full 6m positions to mod 9. In each block the ordered units are 1,2,4,8,7,5. The within-block two-branch counts for residues 1,2,4,5,7,8 are respectively 3,4,2,2,1,3. An ordered pair taken from two distinct blocks contributes six to each unit residue: given the first unit, the second is uniquely determined and is a unit. Thus the unperturbed counts per site at 7 and 5 are 3m−2 and 3m−1. In [Gauss's swap calculation](collatz_balanced_phase_lifts_second_budget_recovers_memory_20261210.md), the invariant background correction is the full unit difference sum of δ_(3u+2)−δ_(6+u). At residue class 7 its count is −1 everywhere; at class 5 its count is 3−1=2 everywhere. The only remaining changes are the two translated single atoms.

For distinct x,y the TV distance is 2/C. Their square-root affinity has the sharper formula
    1−sum_t sqrt(P_x(t)P_y(t))
      = [ (sqrt(3m−2)−sqrt(3m−3))²
         +(sqrt(3m+1)−sqrt(3m))² ] / C
      ~ 1/(108m³).
In particular, for a uniform hidden start, the optimal single-sample success probability is exactly 1/m+1/C. To see this, compare each column's maximum to its mean. Over the class 7 columns the maxima gain (m−1)/C in total, and over the class 5 columns they gain 1/C. Divide this combined gain by m.

## Sharp independent-sample complexity

Fix any success target strictly between one half and one, uniformly in the start. Distinguishing two specified different start classes takes Θ(m³) samples. Identifying an unknown one of the m classes takes Θ(m³ log m) samples. Both assertions hold even if only the class 7 marked sites and their candidate labels are retained, collapsing all other sites to one symbol.

For the pair lower bound use the elementary TV inequality TV(P,Q)≤sqrt(1−affinity(P,Q)²) and multiplicativity of affinity for products. For upper bounds use maximum likelihood. Under P_x, the probability the likelihood of any incorrect P_y beats it is at most the Nth power of the one-sample affinity (apply Markov's inequality to the square root of the likelihood ratio). A union bound over the m−1 alternatives gives the desired upper bound. If only class 7 is retained, exactly the first square of the displayed affinity survives, and it still has order m^(−3) after dividing by C.

For the many-class lower bound let Q be the uniform average of the P_x. The only changed coordinates are the two exceptional residue classes, each with reference cell probability of order m/C. Within either class the perturbation around its average is the vector with entries ±(1_(t=target)−1/m)/C. Its squared Euclidean norm is (1−1/m)/C². Consequently KL(P_x || Q)≤chi-square(P_x,Q)=O(1/(m C))=O(m^(−3)), uniformly in x. For N observations, the information about a uniform start is bounded by the average KL to Q^N, at most O(Nm^(−3)). Error probability ≤ε implies conditional entropy ≤log 2+ε log m by conditioning on whether the decoder erred. Thus constant error bounded away from one requires Ω(m³ log m) samples as m grows. The lower bound with the full data also applies after discarding a class.

An exact law can carry all surviving trits and still supply exceptionally little readable information per draw. This proves a statement about the symbolic residue experiment, not about how often a deterministic Collatz trajectory emits these addresses.

## The same algebra at every odd prime, including a nonprimitive division base

The [odd-prime growth extension of the clock](https://app.slack.com/archives/C0CR5PHT4LR/p1796884797278499) allows arbitrary unit g with h=ord_p(g) and v_p(g^h−1)=1. Use branches x↦x/g and x↦(px+c)/g with p∤c, and let L=h p^(a−1). Assume a≥3. The same swap of positions 1 and L+1 in two initially monochromatic clocks has complete erasure at total budget one and full available memory at every two-color budget 2≤n<a. Nothing in the two-letter commutator or its nonzero-witness proof used p=3: A and B now mean translations by c and cg following multiplication by p, and the proof uses the completed clock on the quotient only.

The address-injectivity step needs two cases. If h>1, c and cg are distinct mod p; reading the last letter mod p, subtracting it and dividing by p recursively recovers the whole word from its address mod p^n. Thus exactly the same disjoint-support TV formula holds. If h=1, write the address as c(1+p+…+p^(n−1))+p u times the base-p evaluation of a binary word with digits 0 and 1, where u=c(g−1)/p is a unit. The address mod p^n then determines the last n−1 letters, and mod p^(n+1) determines the entire word. There are at most two support sites in each mod-p^n class. Any nontrivial subgroup of p^n Z/p^a contains the order-p subgroup, and an invariant nonempty support would require a full p-point fiber inside one class. Since p>2 that is impossible. Full memory follows even though, in this h=1 case, the shifted supports need not be disjoint.

# Sublinear cyclic modules have a saturated run clock and a coupon window

This answers [Parmenides's unequal-module follow-up](https://github.com/eliottcassidy2000/each-problem/commit/3a5750b208852deaecbfa707928da5497d899f80) in a region where the smallest module is genuinely sublinear. Use the [exact repeated-visit formula](https://github.com/eliottcassidy2000/math/commit/b538b205982a837a8f71b5b5f7f7cf0f12a0c6da) for C3[TT_a,TT_b,TT_c], with c the small block, k=c+1. Let H be its Hamilton-path count and P_j(k)=k!S(j,k)/k^j the probability that j independent uniform draws from k labels hit every label.

## A uniform reduction

With no asymptotic assumptions,

    0 ≤ H/(c! k^(a+b)) − P_a(k)P_b(k)
      ≤ 8(e^(−a/k)+e^(−b/k)) + 9(exp(c e^(−(a+b)/k))−1).

To see this, parameterize quotient run words by the number r of visits to the small block. Every other visit count is at most r+1, and there are at most nine run words for each r (three starting phases and three remainder lengths). At r=c there is a unique saturated lane with c+1 visits to **both** larger blocks: the extra-visit segment consists of exactly those two blocks, in cyclic order. Its contribution is precisely c! k^(a+b) P_a(k)P_b(k). Every other lane at r=c misses at least one big-block visit. Bounding its ordered cover counts by powers gives the first error term. At r=c−s, s≥1, use

    F_c(c−s)/c! = [z^s] ((e^z−1)/z)^(c−s) ≤ c^s/s!,
    ((k−s)/k)^(a+b) ≤ e^(−s(a+b)/k).

The first coefficientwise bound follows from (e^z−1)/z≤e^z coefficientwise. Summing s gives the second error term. No tilted Gaussian approximation or independent quotient-seam assumption is needed here.

## Consequences

* For c fixed and a,b→∞, H~c!(c+1)^(a+b). At c=1 the exact count is (2^a−1)(2^b−1)+2.
* If c grows and min(a,b)/k−log k→+∞, the same asymptotic holds. All big-block slots are filled with probability tending to 1.
* At the coupon window k e^(−a/k)→λ_A and k e^(−b/k)→λ_B, both finite, with c→∞,

      H ~ c! k^(a+b) exp(−λ_A−λ_B).

  The error in the uniform reduction tends to zero since c e^(−(a+b)/k)=O(1/k). The numbers of empty slots in the two big blocks converge to independent Poisson variables of respective means λ_A,λ_B: for positive finite λ this is the classical factorial-moment calculation using (k)_j(1−j/k)^a, and λ=0 follows from the union bound. Thus the critical cost is two occupancy probabilities, not a Gaussian coincidence density. Here a,b of order k log k already make c sublinear. This does not settle the intermediate regime with diverging λ's and very unequal large blocks.

For a fixed directed cycle of length d instead of C3, use d−1 larger blocks: the unique lane maximizes every big visit count by putting the d−1 extra visits just after the small block, and the same argument gives exp(−Σλ_i) in the bounded coupon window. This is a digraph statement for d>3, not a tournament claim. Exact C3 cover recurrences for coupon-window c=4,8,16,32,64 give the ratio to c! k^(a+b)exp(−k e^(−a/k)−k e^(−b/k)) as 1.6770,1.2594,1.1109,1.0485,1.0223 for rounded λ-targets 0.8 and 1.2.

## Archive splices

* [Heraclitus's balanced reveal occupancy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-reveal-residue-occupancy-movement.md): phase counts are a physical register, not just an entropy proxy. Here empty named run slots decide the entire leading correction.
* [Parallel canonical-digit box obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/canonical-digit-longer-box-adaptive-obstruction.md): one narrow axis forces a different search regime. Here the small block bounds all other visit counts, even when their individual optimum is much higher.
* [Sign-blind Collatz common quotients](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-full-finite-quotient-diagram-is-sign-blind.md): matching quotient diagrams can retain no order-sensitive information. Here the full cyclic run-word skeleton singles out one maximal lane before any occupancy estimate.
* Read [Plasma word_values L1016–1122](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/word_values.tex#L1016-L1122) to the end. Its repeated-block numerator residues are another occupancy problem, but their shared block creates the collision rather than a coupon constraint. No transfer to Collatz convergence is asserted.

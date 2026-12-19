# Exactly when the biased parallel Gilbreath clock becomes fair

Use the [parallel synthetic ring](https://github.com/eliottcassidy2000/math/blob/97a5b5a978a350cdd6e9a4920efc6b700040b3a3/research/littlewood-gilbreath-parallel-ring-hot-cluster-clock.md), with iid parity seed P(1)=p, and conditional P(2|even)=θ∈(0,1), θ≠1/2. Write q=1−p and ρ=1−2θ. The [fixed pre-dyadic](https://github.com/eliottcassidy2000/abstract-structures/blob/83c0c2d4536d9b8ea96df13d1eed6d9c267157ae/abstract-concepts/gilbreath-parallel-ring-all-fixed-pre-dyadic-phases.md) and [two-sided fixed-phase](https://github.com/eliottcassidy2000/math/blob/de0a7bb01c58f5efb657ae5b059d560c51de9c2f/research/erdos-gilbreath-biased-parallel-dyadic-clock.md) results show that not every sparse phase becomes fair. Here is an exact test at arbitrary depths t→∞:

> The biased clock has the fair-mark Poisson extinction law in the scale n q^t→s if and only if the number of 1s in the binary expansion of t+a tends to infinity for every fixed integer a≥0.

Equivalently the minimum popcount in every fixed forward window at t tends to infinity. Checking t alone is not enough: at t=2^h−1 it grows without bound, while t+1 has popcount one.

## Exact character read at all depths

Condition on an eligible run with J output sites. Let H be its hot word, and let f be the polynomial of a binary linear test on those sites, deg f<J. The input stencil of the test is (1+w)^t f, using the named order of the even interval. If wt is its Hamming weight then E(−1)^(test on H)=ρ^wt, by independence of the input hot bits in that interval.

Choose a dyadic B≥J and write t=BA+r with 0≤r<B. Set g=(1+w)^r f. Since deg g<2B, for each residue j modulo B the coefficients of g are either zero, one, Z, or 1+Z, writing Z=w^B. Now (1+w)^t f=(1+Z)^A g. Different residues do not interfere. Count c₁ residue columns of the forms 1 or Z, and c₂ of the form 1+Z. Lucas's binary product identity then gives the exact finite formula

    wt((1+w)^t f) = c₁·2^popcount(A) + c₂·2^popcount(A+1).

At least one c is positive for f≠0. For every fixed J, both terms' powers tend to infinity under the criterion: popcount(A) differs from popcount(t) by at most log₂B, and popcount(A+1)=popcount(t+B−r). The latter is a shift in a fixed finite set. Therefore all nontrivial fixed-length characters vanish, and the limiting hot word in each fixed J is uniform.

Conversely, if a fixed shift a has bounded popcount along a subsequence, choose J=a+1 and f=(1+w)^a. The corresponding stencil has weight 2^popcount(t+a), so this character does not vanish along that subsequence. In particular its contribution cannot cancel from the probability of a cold word: for t≥1 every nonzero stencil has even weight, since it vanishes on evaluation at w=1, hence every Walsh contribution to P(H=0^J) is nonnegative even if θ>1/2.

## From the word test to the extinction law

For any t define the theoretical cold probability
    C_t = sum_(J≥1) p q^(J−1) 2^(−J) sum_(deg f<J) ρ^wt((1+w)^t f),
including zero polynomial of weight 0. The J tail is uniformly bounded by q^J. The same guarded independent-block argument as the unbiased ring yields P(all binary at t)=exp(−n p q^(t+1)(1−C_t))+o(1) whenever n q^t→s∈(0,∞), without imposing a limiting binary phase on t. Uniformity follows by first keeping finitely many J and then bounding omitted marks by the geometric tail. For fair marks, C_t is p/(2−q). Under the stated criterion all fixed-length Walsh sums converge to their fair value, giving the fair extinction law. If the criterion fails, positivity gives an excess over that fair cold probability bounded away from zero along a subsequence (use the one fixed J=a+1 with bounded weight), so the fair extinction law cannot hold.

This is a classification of when a finite-biased *synthetic* parallel entrance gives the fair Poisson probability, not an independence or parity-run estimate for actual prime gaps.

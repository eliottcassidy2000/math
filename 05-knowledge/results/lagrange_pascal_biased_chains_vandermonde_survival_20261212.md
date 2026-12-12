# Biased Pascal chains: exact determinant and a Vandermonde survival law

**Proved.** Take r independent d-bit ranks with Bernoulli parameters p₁,…,pᵣ∈(0,1), with the chain read from the *lowest* to the *highest* rank in binary Pascal forcing mod 4. Put z_i=p_i/(1−p_i). For strictly increasing biases the infinite-prefix survival probability is
$$
\prod_{i<j}(1-z_i/z_j).
$$
In particular biases 1/4,1/2,3/4 retain a three-rank chain forever with probability 32/81, whereas [three equal fair biases](https://github.com/eliottcassidy2000/math/commit/cdad42d981cbb441ed8ddcd271da9f32291b692a) give probability of order d^(−3/2). If any two adjacent biases are equal the infinite survival probability is zero. For every choice of biases the finite chain probability has exact exponential rate
$$
\lim_{d\to\infty}-d^{-1}\log P_d
=\min_{v_1\le\cdots\le v_r}\sum_i D(v_i\|p_i),
$$
where D is the Bernoulli relative entropy and 0≤v_i≤1. The rate is positive precisely when a bias inversion occurs. This is an annealed r-chain law and not [the quenched single-wall exponent](https://github.com/eliottcassidy2000/math/commit/0432ccba3bcb82e1f4ee542109c8b33f340d30c7).

## The exact endpoint determinant

The forcing test is prefix dominance. Write X_i(t) for the number of 1s through time t in rank i, and x_i=i−1. The walks x_i+X_i(t) stay strictly ordered exactly when the original prefix counts stay weakly ordered. Fix ordered endpoints y₁<⋯<yᵣ. For unweighted paths, the number with these endpoints and no intersections is
$$
\det_{i,j}\binom{d}{y_j-x_i}.
$$
This is the [Gessel–Viennot determinant](https://www.sciencedirect.com/science/article/pii/0001870885901215): a nonidentity endpoint permutation must intersect because each walk changes by at most one at a step. For the biased paths all configurations with those fixed ordered endpoints have the same weight
$$
\prod_j (1-p_j)^d z_j^{y_j-x_j}.
$$
Multiply and sum over ordered endpoints to get an exact finite identity, with out-of-range binomials zero. This avoids wrongly assigning different path weights to a single common LGV network; the different biases are inserted only after grouping by endpoints.

Expand the determinant by permutations σ of endpoint assignments. In the σ-term the walk terminating at endpoint j has step bias p_j and start x_(σ⁻¹(j)), and the endpoint weight differs from that walk’s true probability by the constant z_j^(x_(σ⁻¹(j))−x_j). Thus the normalized signed term is this product times the chance those permuted-start walks end in the designated order, with no path-order restriction on that term.

For strictly ordered p_j, the law of large numbers makes each of those endpoint-order probabilities tend to 1, even with permuted fixed starts. The remaining signed constants sum to the determinant det(z_j^(i−1)) divided by ∏z_j^(j−1), giving the Vandermonde product above. The events of prefix ordering through d decrease to eternal ordering. If two adjacent biases are the same, their difference path is a lazy symmetric nearest-neighbor walk, recurrent and almost surely reaching the forbidden difference −1. An inverted adjacent pair cannot survive by the law of large numbers. These cases exhaust the infinite-survival alternatives.

## Exponential rate even with inversions or ties

The event requires the terminal empirical counts X_i(d)/d to be in nondecreasing order. Summing the elementary binomial large-deviation bound over at most (d+1)^r empirical vectors gives the upper probability bound with the stated optimization rate. Conversely take parameters v_i strictly increasing in (0,1), arbitrarily close to any ordered minimizer. Under the v-law there is a fixed positive chance of never colliding by the product calculation. With probability tending to one the empirical fractions fall in a fixed small neighborhood of v, so the intersection with the prefix-order event still has probability bounded below. On that neighborhood the p-law likelihood relative to the v-law is ≥exp(−d[∑D(v_i||p_i)+o_η(1)]), with the neighborhood radius η tending to zero. Taking η→0 and then v to the minimizer gives the matching rate. No claim about polynomial prefactors is needed in the tied or inverted cases.

## Exact replay

Compared the determinant sum to a direct weighted transition on the ordered empirical-count vectors, for d=0,…,9 and seven parameter lists of lengths two through four, giving 70 exact comparisons. The weights have denominator 4^(dr) when the biases are quarter multiples, so all arithmetic is integer. At (1/4,1/2,3/4) the first four probabilities are 48/64, 2592/4096, 148608/262144 and 8812800/16777216, decreasing toward 32/81.

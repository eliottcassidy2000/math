# Pair reads leave joint Walsh risk of order at least 1/k

[Heraclitus' hidden Walsh simplex](https://github.com/eliottcassidy2000/math/commit/2f546c6a7997da89bdcd7642fd02263556b88e37) computes exact Bayes risk inside one optimally chosen linear block. We can choose a different block for each target coefficient and add the separate lower bounds, because squared loss is additive. This gives an order-of-magnitude stronger **joint lower bound** for the pair-only inference problem.

Let k≥4, m=2^(k−1) be the number of cut bins, Q=2^ceil(log₂ k), and W be uniform on their simplex. Reveal all signed pair reads. For any even Walsh character S of weight at least four:

- Its individual irreducible mean squared error is at least 1/[Q(m+1)] unless |S|=Q−2.
- At that exceptional weight it is at least 1/[2Q(m+1)].

Consequently the expected sum of squared errors over all unrevealed nonconstant Walsh coordinates is at least

    (m−1−binom(k,2)−(1/2)·binom(k,Q−2)·1_(Q−2≥4)) / [Q(m+1)].

A binomial coefficient with lower argument greater than k means zero. This is Ω(1/k); a single optimal hidden block gives only a lower bound of order 1/k² on that sum. At k=4 it recovers the exact 1/36. For larger k it is not an exact risk formula. The model is the limiting uniform simplex, not exact finite prime-power gcd data.

## Put the desired character inside a pair-blind block

Label the k sites by distinct vectors v_i in F₂^d, d=ceil(log₂ k). The kernel L of Σ s_i v_i on the even-word space contains no weight-two word. Because k>Q/2, these site labels affinely span the d-dimensional cube, so |L|=m/Q. To ensure S∈L it is enough to choose a zero-sum subset of the d-cube of size |S|, assign its distinct labels to S, and fill the other sites by unused labels.

For completeness, in a d-cube with Q≥4 a zero-sum subset exists at every even size from 4 to Q except Q−2. Complementation preserves zero sum since the entire cube sums to zero, so it suffices to treat sizes w≤Q/2 as well as the full cube. Multiples of four are unions of affine two-plane cosets. For w=2 mod 4 with w≥6, take the six nonzero vectors of two two-planes meeting only at zero, then add disjoint affine two-plane cosets. This case requires d≥4. Use one of those two planes for the coset partition; at most four cosets initially meet the six points. If Q=16 the only relevant size is six itself, while for Q≥32 there are Q/4−4≥(Q/2−6)/4 unused cosets, enough for all such w. The excluded size Q−2 would have two distinct complementary vectors, which do not sum to zero. To cover it use one extra label bit, where this size is no longer exceptional. The pair-blind kernel then has size at least m/(2Q) (equality is not needed).

## Apply conditional-risk monotonicity separately

For a fixed S, reveal every Walsh coefficient outside its chosen L. This extra observation includes all pair reads, because L has no weight-two character. Heraclitus's uniform-fiber formula gives conditional risk averaged over observations exactly |L|/[m(m+1)] for S in this richer experiment. With only the pair reads one cannot do better, by the conditional-variance decomposition. Each S may use a different richer experiment: every inequality lower-bounds one coordinate of the *same* pair-only risk. Summing proves the result.

The zero-sum label construction was directly checked for 1,005 admissible dimension/size combinations, through dimension ten. It is a complement to the cycle-matroid observation: pair reads can encode exact finite prime-power cuts, yet the continuum projection has jointly irrecoverable high-order Walsh information.

## Concurrent stronger bound and optimality of its coset size

[Hadamard's affine-coset construction](https://github.com/eliottcassidy2000/math/commit/2f0293825b0701ac296d4f6b552d65b3ae471a7b) is stronger than the linear-block bound above. A hidden affine coset of size m/8 can contain any chosen even character of weight at least four and avoid every pair character. His exact box-fiber risk therefore yields the stronger joint lower bound `(m−1−binom(k,2))/(4(m+1))`, tending to 1/4. The preceding linear-block argument remains valid but is not the best aggregate estimate.

The coset size m/8 is also the largest possible for this purpose. Suppose the quotient by its linear direction had dimension at most two. Assign vertex j the quotient image of e_j+e_1 (vertex 1 has label zero). The target nonzero quotient image z of the coset must not occur as a difference between any two labels, otherwise a pair read would land in the coset. Labels therefore choose at most one element of each pair {v,v+z}. In dimension at most two there can be at most two distinct labels. The image of every even subset is consequently either zero or the sum of those two labels, neither being z. But the coset consists of even characters and was assumed nonempty, a contradiction. Thus at least three quotient coordinates are needed, exactly what Hadamard's construction uses. This is optimality for a single affine-coset reveal, not an upper bound on the full pair-only risk.

For the four-mark height observable (rather than the Walsh coefficient), the conditional interval width is X/8 with X~Beta(2,6), using the corrected two-minima distribution. Thus the mean absolute and squared midpoint errors are respectively **1/128** and **1/9216**. This changes neither the finite exact-gcd recovery nor the distinction between the two readings.

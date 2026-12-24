# Every pair of distinct skew difference directions has covariance −1/4

Let G be an odd finite abelian group of order n, P its nonzero antipodal classes, and m=|P|=(n−1)/2. Choose a uniform skew set S. Define N_[d]=|S∩(S+d)| (the count is the same for −d) and X_[d]=N_[d]−(n−3)/4. Then, exactly,

    Cov(X) = (m I − J)/4.

There is a more informative named identity. Choose a representative a for each class, and let s_a be its independent uniform membership spin (±1), s_(-a)=−s_a. For each unordered distinct pair of representatives a,b, put a column +1 at [a−b], −1 at [a+b], and multiply it by s_a s_b. The sum of these weighted columns is the vector 2X.

## Proof

For fixed nonzero d, expand both membership indicators using the spins at x,x+d, omitting x=0 and x=−d. The two linear sums cancel, since their omitted spins are opposite. Among the products the unique fixed edge under x↦−x−d is x=−d/2; it contributes −1. This gives the mean (n−3)/4. Every other product pairs with its reflection with equal sign. For two distinct antipodal classes represented by a,b, the step [a−b] joins equal representative signs and [a+b] joins opposite signs. The coefficient in X is respectively +1/2 and −1/2. Both direction classes are nonzero and distinct because doubling is bijective.

The map from unordered pairs of antipodal classes to unordered direction pairs is bijective: from representatives u,v for the directions the inverse pair is represented by (u+v)/2 and (u−v)/2. Changing any signs or swapping the directions only swaps or negates inverse representatives. The coefficient matrix is therefore an oriented incidence matrix of the entire complete graph on P, with permuted columns. Distinct unordered spin products are orthogonal and unit variance, so the covariance is one fourth the complete-graph Laplacian. In particular there is exactly one linear conservation law for m≥1, namely the sum of all centered direction counts is zero. No statistical independence between these reads is claimed.

## First higher-order bridge

For weights w on P, the centered scalar 2Σ w_d X_d equals Σ_(a<b) q_ab s_a s_b, with q_ab=w_[a−b]−w_[a+b]. Its third moment is exactly 6 Σ_(a<b<c) q_ab q_bc q_ca: of all products of three edges, only a triangle has every spin exponent even. This retains a named triangle bank after the covariance has forgotten the input-edge permutation. It works for directions in different translation subgroups and generalizes the setup of [the dependent d,2d cubic](https://github.com/eliottcassidy2000/each-problem/commit/81f1ec61f01a0cca8a6b19b2237e79e77a18a1a4).

## Check and scope

Checked 213 covariance entries by full skew-set enumeration over cyclic orders 3,5,7,9,11,13,15 and the noncyclic products C3×C3, C3×C5 and C3×C3×C3. The proof is exact for all odd finite abelian groups. No full joint distribution, limit law, homology consequence, or Collatz convergence is asserted.

The [Plasma entropy counting step](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L466-L506) bounds competing empirical laws by a strict per-letter entropy gap, using a sequence of finite cylinder neighborhoods. An all-direction covariance is an exact second-order read, not an entropy gap. The named cubic is a concrete example of what is not present in that covariance matrix.

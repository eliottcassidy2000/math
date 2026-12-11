# An exact conditional uncertainty law for hidden Walsh cosets

This concerns the limiting uniform cut simplex of golden phase allocations, not exact finite divisor comparisons. Write M for the number of cut bins and identify their labels with a finite binary group G. Let W be uniform on the simplex on G. Every nonconstant Walsh coefficient is T_χ=Σ W_z χ(z).

**Theorem.** Reveal every Walsh reading except a nontrivial affine coset aH of the character group, where H is a subgroup of size g and a is not in H. The conditional law of the missing g coefficients becomes a product of uniform intervals after a g-dimensional Walsh transform. The interval widths, divided by 2g, have Dirichlet distribution with g parameters 2 and one residual parameter M−2g (omit the residual when it is zero). The expected conditional covariance in the original missing coefficient frame is exactly

    2g / [M(M+1)] · Id_g.

In particular, for four phases there are eight bins, six pair reads, and one hidden four-way parity. The Bayes mean-square error is **1/36**. In the direct two-minima calculation, survival (1−u−v)^7 gives a sum distributed as Beta(2,6), not Beta(2,7). The interval computation itself is unchanged.

**Proof.** The group of labels can be partitioned into 2g classes indexed by a sign ε=a(z) and by the restrictions z|H, denoted b. All classes have size M/(2g) by character orthogonality, because a is independent of H. Vary only the hidden coefficients by ΔT_(aχ), χ∈H. In the inverse Walsh formula the effect on each cell in class (b,ε) is

    M ΔW_z = ε X_b,    X_b = Σ_(χ∈H) ΔT_(aχ) χ(b).

All positivity constraints in a class reduce to its minimal W value m_(b,ε). Thus in the X frame the fiber is a box: X_b ranges independently from −M m_(b,+) to M m_(b,−), when centered at the original sample. This is a linear change of coordinates and the starting simplex has constant density, so the conditional law is uniform in that box. Translating the fiber origin has no effect on its widths or covariance.

Now define B_(b,ε)=(M/(2g))m_(b,ε). The joint survival event B_j≥u_j translates the original simplex by a known mass Σu_j, leaving a smaller simplex of volume proportional to (1−Σu_j)^(M−1). This is exactly the survival law of the first 2g coordinates of Dirichlet(1,…,1,M−2g). Add each pair of minima to get the claimed Dirichlet(2,…,2,M−2g) law for the normalized widths. A single unscaled width therefore has mean square (2g)²·6/[M(M+1)]. Conditional variance of its uniform coordinate is width²/12. Applying the inverse Walsh transform on H averages these variances with squared coefficients 1/g²; the averaged off-diagonal terms cancel by orthogonality. This yields 2g/[M(M+1)] on each missing coordinate. For g=1 and M=8 that gives 2/(8·9)=1/36.

**Interpretation.** Any two distinct unread nonconstant Walsh characters form such a coset of size two. With M cells their individual loss is 4/[M(M+1)], exactly double the one-missing-character loss. When g=M/2, observing all other characters does not improve the mean-square prediction of any missing character: the conditional risk equals its unconditional variance 1/(M+1), although the widths themselves remain observed-dependent. The result exposes a quantitative geometry of coarse reads; it does not replace the `gcd` divisor atoms that recover exact finite arithmetic phases.

Replay: `03-artifacts/scripts/hadamard_golden_walsh_hidden_coset_replay_20261211.js`. Deterministic-seed volume simulation is a sanity check, not used by the proof.

## Pair reads miss a quarter of every higher-order coefficient's variance

Let there be k≥4 phase labels, so M=2^(k−1) and the character group is the even-weight subspace of F₂^k. Pair reads correspond to weight-two characters. Every even character c of weight at least four belongs to an affine coset of size M/8 that avoids the trivial character and all pair characters, and no larger affine coset can do so.

For the upper bound, let the quotient by the coset's direction subspace have dimension t and let a≠0 be the image of the coset. Write the images of pair characters as l_i+l_j by marking one reference label with l_k=0. The labels l_i affinely span the quotient because the pair elements generate the even-weight subspace. Avoiding a means the set of distinct labels contains at most one from each antipodal pair {x,x+a}. Thus it has at most 2^(t−1) elements, but affine spanning requires t+1. This forces t≥3.

For the construction, choose four sites in the support of c. Give them the transport labels 0,e_1,e_2,e_3 in F₂³, and label every other site 0. The induced quotient map on even vectors sends c to e_1+e_2+e_3, whereas every pair read maps to a vector of weight at most two. Thus its fiber over the triple sum is the desired coset of size M/8. The constant single-parity case at k=4 is the first member of this construction.

Reveal all characters outside that coset, which is a strictly finer readout than the pair reads alone except in the four-phase case. The coset theorem gives risk 1/[4(M+1)] for c. Removing extra readings cannot reduce Bayes risk, so **for every higher-order Walsh coefficient, all pair reads leave at least a quarter of its unconditional variance**. This says more than a count of lost coordinates: it is a uniform obstruction to prediction of each one separately.

## Loss for the common intersection height

In the golden overlap model the intersection exponent is H*=1−W_0/2, where W_0 is the all-agree bin. Under any hidden-coset experiment as above, its conditional interval has random length (g/M) B, where B is Beta(2,M−2) (degenerate at 1 if M=2). Indeed only the box coordinate belonging to the class of 0 affects W_0, with slope 1/M in magnitude. Therefore the exact Bayes absolute and squared errors respectively are

    g/(2M²),     g²/[2M³(M+1)].

For four phases, M=8 and g=1, this is **1/128 and 1/9216**. For arbitrary k≥4 use the largest pair-avoiding coset g=M/8. The more informative coset experiment is already unable to predict the height more accurately than 1/(16M) in absolute loss and 1/[128M(M+1)] in squared loss. Those quantities are also rigorous lower bounds for conditioning on the pair heights alone.

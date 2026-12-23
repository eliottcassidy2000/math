# Exact local seam law conditional on the entire block profile

Continue the [independent occupancy theorem](https://github.com/eliottcassidy2000/math/commit/1c3f42261a45042b8d6b3711dd0dcf7116a3e877). For d>=2 active alphabets let a_i=q_i-1, N=1+sum a_i, H_i=N-a_i. Given an allowed block-size profile b_{i,k} (k>=1), put b_{i,0}=H_i-sum_{k>=1} b_{i,k}. Choose a sharp family uniformly CONDITIONAL on this profile, then choose a uniform word. Let K_i be the number of its neighbors through the incident i-block, zero if absent.

**Theorem.** The conditional joint distribution of K_i is a simple mixture:

1. Pick a mandatory color I with probability a_i/(N-1).
2. In that color sample a size-biased occupancy: P(K_i=k | I=i, profile)=k b_{i,k}/a_i.
3. Independently in each other color sample the complementary-biased law P(K_j=k | I=i, profile)=b_{j,k}(N-1-k)/(N(H_j-1)).

Both laws normalize exactly. The mandatory law sums to 1 by sum k b=a; the other sums to [H(N-1)-a]/[N(H-1)]=1. In particular at least one color incident is mandatory; avoidance of a set S has probability

    (1-sum_{i in S} a_i/(N-1))
      product_{i in S} [(N-1)/N * (H_i-b_i)/(H_i-1)].

The marginal P(K_i=k)=(k+1)b_{i,k}/N (including k=0) counts physical incidences. Mixing over the independent occupancy profiles reproduces the unconditional seam law; this is a refinement to conditioning on all block sizes. The expected conditional positivity-read budget is sum_i (a_i+b_i)/N; its entire PGF is the mandatory-color mixture of independent Bernoulli laws with success probabilities 1 minus the displayed avoidance factors. The full joint distribution of physical degree sum K_i follows by convolution of the stated size laws.

## Proof

Use the marked species P_i(v)=1+sum y_{i,k}v^k/k!, R=z product P_i(V_i), V_i(s)=s/P_i(V_i(s)), with s=x_i R. To mark the size of each root block replace the root factor P_i by Q_i(v)=sum_{k>=0} t_{i,k} y_{i,k}v^k/k! (y_{i,0}=1). The rooted marked function is R times product Q_i(V_i)/P_i(V_i). At the chosen sizes k_i we can use Q_i(v)=y_{i,k_i}v^k_i/k_i!. Lagrange in z and coefficient extraction in x gives the root-size coefficient

    (1/N) (product A_i + sum_i D_i product_{j != i} A_j),
    A_i=[s^a_i] P_i(V_i(s))^(N-1) Q_i(V_i(s)),
    D_i=[s^a_i] P_i(V_i(s))^N s(d/ds)(Q_i(V_i(s))/P_i(V_i(s))).

Let X_i=[v^a_i]P_i(v)^(H_i-1)Q_i(v), Y_i=[v^a_i]v P_i'(v)P_i(v)^(H_i-2)Q_i(v). Under substitution s=vP_i(v), formal residue gives A_i=X_i+Y_i. Product differentiation gives D_i=a_i A_i-NY_i. Since sum a_i=N-1 the coefficient simplifies to product A_i - sum_i Y_i product_{j != i} A_j.

Now extract the fixed profile marks. Set C_i=(N/H_i)[v^a_i]P_i(v)^H_i, the unmarked scalar factor. Extracted X_i/C_i=b_{i,k_i}/N, by selecting one of H_i labeled slots with occupancy k_i. Because the selected Q monomial has degree k_i, Y_i=(a_i-k_i)/(H_i-1) X_i. Consequently A_i/C_i= b_{i,k_i}(N-1-k_i)/(N(H_i-1)), and Y_i/A_i=(a_i-k_i)/(N-1-k_i) whenever A_i is nonzero. The denominator is positive (d>=2). Dividing by the unmarked root coefficient (1/N)product C_i gives

    N product_i(A_i/C_i) * (1-sum_i (a_i-k_i)/(N-1-k_i)).

Use identity

    1-sum_i (a_i-k_i)/(N-1-k_i)
      = sum_i k_i(H_i-1)/((N-1)(N-1-k_i)).

Substituting cancels A_i on the mandatory color and proves the mixture. Terms with b_{i,k_i}=0 contribute zero; no ratio is required. This is an identity of coefficients of formal power series; no convergence assumption is needed.

## Exact finite check

Enumerate the N-subsets of each full product, filter active alphabets and forest pair projections; group by entire block excess profile and by every possible root excess vector, including infeasible vectors. Compared every conditional count to the above rational expression. For (3,3,2), (4,2,2), (3,3,3), respectively 18,564, 8,008, 888,030 subsets checked; 72, 48, 216 conditional profile/vector cells, all exact matches (numeric comparison tolerance 1e-7 on integral expected counts). This checks full profile conditioning, not just presence of a color.

## Three historical analogies with exact carriers

- [AS-C15 affine centroid and Paley split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/golay-affine-centroids/archive-notes.md): fixed global cells can hide nonuniform marked local types. Our size-biased vs complementary-biased split is an exact conditional law; it is not an identification with the Golay numbers.
- [AS-C17 triangle book local capacity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/triangle-capacity-saturation/archive-notes.md): local capacity must refer to the same physical vertex. This law conditions the simultaneous profile on one root rather than combining independently chosen witnesses.
- [AS-C19 inverse totient prime-loan support exchange](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/inverse-totient-support-exchange/archive-notes.md): fixed global inventory and local compatibility are different constraints. The mixture expresses exactly the coupling left by a fixed inventory, not a transfer to arithmetic inverse totients.

The root statistic is stronger than the color-count read budget but does not give the maximum over all words (the words are dependent). Unrestricted Erdős #151 and other conjectures are not resolved by this finite sharp-family model.
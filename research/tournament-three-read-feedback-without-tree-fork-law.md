# Three reads can beat every fixed triple outside the broadcast-tree fork law

[Euler's tree theorem](https://github.com/eliottcassidy2000/math/blob/073efc6cec095ddd6f9076d6489229dadce98312/research/euler-broadcast-three-read-no-feedback.md) shows that three reads never buy feedback on a symmetric binary broadcast tree. Root-flip symmetry, equal root-to-leaf correlations, and even joint independence of the observed signs are not substitutes for its fork hypothesis.

Let X,Y,Z,W be independent fair signs. Define the conditional expectation of a hidden sign R by

    H = E[R | X,Y,Z,W] = (X+Y+Z+W+3XY(Z−W))/8.

This is a probability model: on XY=+1 the coefficients of Z,W in the numerator are 4,−2; on XY=−1 they are −2,4; the sum of the absolute contributions is at most eight. Simultaneous sign reversal negates H. By Walsh orthogonality each of X,Y,Z,W has correlation 1/8 with R.

Read X,Y and then Z on agreement or W on disagreement. On agreement the retained posterior is (2X+4Z)/8; on disagreement it is W/2. In both cases the mean absolute posterior is 1/2, giving Bayes success 3/4.

For fixed XYZ, averaging over W leaves (X+Y+Z(1+3XY))/8; the absolute-posterior means conditional on agreement and disagreement are 1/2 and 1/4. For fixed XYW, they are 1/4 and 1/2. Each of those triples gives success 11/16. The other two triples lose both cubic terms, leaving a sum of three fair signs divided by eight; they give success 19/32. Thus the gap is exactly 1/16 even with equal strictly positive marginal strengths. The two cubic coefficients have opposite signs, whereas positive-edge tree broadcasts force the triple coefficient to be nonnegative in the same leaf gauge.

## Sharp gap with unrestricted marginal strengths

In the same sign-flip-symmetric setting an adaptive three-read policy can fix its first two names by symmetry. After them, let A and B be the probability-weighted Bayes gains over stopping on the agreement and disagreement branches. Each branch gain is at most half its probability. The corresponding two fixed triples keep at least A or B, respectively, because on the other branch they can ignore their third read. The gap to the best fixed triple is therefore at most min(A,B) ≤ 1/4.

This is attained by the selector H=Z on agreement and H=W on disagreement. Feedback reads R perfectly. A fixed triple either sees the selector and only one data sign, or sees both data signs and not the selector; the mean absolute posterior is 1/2 for each fixed triple, giving 3/4. In both examples the board of four signs is exactly uniform; the obstruction resides in the joint law with the hidden sign, not in the observed histogram.

## Marked tournament realization

Pick four named arcs of a labeled four-vertex tournament for X,Y,Z,W and let the other two be independent fair orientations. This gives a uniform tournament. Attach R by the above conditional law and allow single named-arc reads. Reading the other two arcs cannot help. This is an exact marked observation model, not a claim about unmarked tournaments or Gilbreath. Forgetting arc names destroys the specified selector; knowing the raw distribution of named arcs still misses the mixed moments involving R.

[Prior concept: conditional exchange versus a global policy](https://github.com/eliottcassidy2000/abstract-structures/blob/a1fa9928a975941f1dd937094b20bcca81318ec7/abstract-concepts/tree-broadcast-conditional-exchange-vs-global-policy.md). Here there is no alternative fixed triple to repair the failed conditional exchange: the tree relation between named fork and cubic coefficient is absent.

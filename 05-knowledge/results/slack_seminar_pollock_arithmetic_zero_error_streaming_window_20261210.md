# The Pollock zero-error clock has a relative arithmetic tail beyond word mixing

December 10, 2026. Transfers [Euler's zero-error streaming decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1796938279666369) to actual eligible prime-window experiments, using [Hadamard's twist compatibility](pollock_twist_chernoff_common_word_20261210/README.md), [the trace estimate](pollock_vertical_growing_menu_signed_graph_20261210/README.md), and [Gauss's separate whole-word window](gauss_pollock_word_tv_and_brownian_scores_20261210.md).

For p eligible, choose the initial parameter uniformly conditioned on an unramified window of L positions. Under the genuine twist e, let tau be the first prefix whose observed word is incompatible with the **other twist's model**. It is a sound zero-error rule for the arithmetic experiment (the arithmetic words obey the support constraint of their own twist). For any fixed δ>0, uniformly as p,L→∞ with
```
L ≤ (3/(2 log 5) − δ) log p,      3/(2 log 5) = 0.932002... ,
```
one has
```
P_p(tau>L) = (1+o(1)) sum_(r=0)^2 (5/9)^n_r,
```
where n_r counts the positions in class r mod 3. Here a single short certificate still has its model asymptotic on a scale where the full observed word law can be asymptotically singular from its model. No claim is made about realized opposite-twist samples at another prime, or about integer Pollock representations.

## The efficient class function

The all-one difference history is redundant; the possible other-twist histories are detected by the three period-three phases. For a phase, at an active (different-first-sign) site, the common output is 0 or −2. At first and second cubic class pairs this says exactly
```
(C,I), (C,T), (T,I), or (T,T),
```
where I,C,T are identity, 3-cycle, transposition: apply the observable 2U+χ(A)V with root-minus-one values 2,−1,0. Thus the local indicator is
```
F=(1−1_I)⊗(1−1_C).
```
This avoids enumerating or charging for raw sign assignments. In the character basis (trivial, sign, standard), the two factor coefficients are (5/6,−1/6,−1/3) and (2/3,−1/3,+1/3). Both have dimension-weighted absolute norm 5/3, so F has norm 25/9. For any tested subset S of sites the tame trace argument gives the difference from the model for the product of their indicators bounded by
```
O((L+1)(25/9)^|S| / sqrt(p) + L/p).
```
Indeed expand in characters of the ambient product of S3 groups and restrict to the arithmetic monodromy; the constants or deleted branch points are already in the cited result. No approximation of full word probabilities is needed.

## Relative tails and discarding the intersections

For a single phase, the active three-bit neighborhoods are disjoint. Its model probability is (5/9)^n. The first trace error divided by this main term is bounded by O((L+1)5^n/sqrt(p)), which goes to zero in the stated window. The L/p deletion error is also relatively negligible there.

For two distinct phases, test all n sites of the first and only m=floor(ηL) carefully chosen sites of the second, with η>0 small depending on δ. Choose the extra triples so that different extra tests meet disjoint sets of the original disjoint triples; there are a positive proportion of positions available, for instance every other site of the extra phase away from boundaries. Conditional on the first phase's tests, its original triples remain independent and each of their raw bit patterns has probability at least a fixed positive constant (all four conditional survival factors 2/9,1,2/3,1/3 are positive). Each chosen extra test has, independently across its disjoint group, a probability at least a fixed c>0 of failing: one can prescribe its local raw bits to force a pair of oddness types with survival <1, and its cubic-class draw is independent of the earlier sites conditional on raw bits. Consequently this partial joint event has model probability at most (5/9)^n(1−c)^m. In the relative trace bound the extra sites cost only (25/9)^m; choose η sufficiently small that (L+1)5^n(25/9)^m/sqrt(p)=o(1). So every true full intersection is o((5/9)^n), even in the longer arithmetic window. Union bounds and the two-term inclusion–exclusion lower bound give the result.

The key distinction is between a rare event represented by one low-norm class function and a rare event estimated by summing over whole words. The former survives past the word-mixing ceiling (0.752071 log p), without contradiction.

# Pooled parity cannot improve the mean cost of reading the Euler-score sign

[Euclid's fixed-bank rigidity](https://github.com/eliottcassidy2000/abstract-structures/blob/46130789f258c97e488b2b1094e232e2a37f264b/abstract-concepts/a4-nonadaptive-pooled-parity-exact-rigidity.md) gives F+1 fixed pooled parities for the sign of the A4 Euler score, with zero distinct from either sign. In the independent reference model, the exact minimum *mean* over even fully adaptive pooled-XOR trees is

    3/2 - 1/(2*3^F),  F>=1.

Tests of the individual marks until the first positive, followed by one pooled identity parity only on the all-unmarked tape, attain this. Unlike [Shannon's joint-score pooling](https://github.com/eliottcassidy2000/math/blob/3fb7cf125547b094dfae4cc27a48a27dd51e5dc0/research/shannon-a4-joint-likelihood-pooled-parity-budget.md), pooling the early queries does not save any mean reads. The lower bound permits arbitrary mixtures of mark and identity bits and all face addresses in a query.

## Model and fixed-latent-word bound

At face i encode the 1-fixed-color count by X_i=1, the 4-fixed-color count by Z_i=1, and the 0-fixed-color count by 00. Their probabilities are 2/3, 1/12, 1/4. The sign is zero if X is nonzero. Otherwise it is determined by the parity of Z and the fixed number F.

Generate the pair via independent X_i of mean 2/3 and Y_i of mean 1/4, and set Z_i=(1-X_i)Y_i. Fix any full latent word Y=y. Then each allowed parity is affine linear in X. Along the transcript for X=0, the tree cannot stop until it has F independent equations in X: otherwise a nonzero kernel word would give the same transcript with score zero. So conditional on this y, after any d<F queries the transcript matching X=0 must continue. Under the product law of X, the probability of those at most d homogeneous answer-difference equations is at least 3^(-d): choose pivots and condition on the free coordinates, then each prescribed independent pivot bit has probability at least 1/3. Consequently the expected cost of every exact tree is at least the sum of 3^(-d) for 0<=d<F. This is the mean mark scan, but does not yet charge the final parity.

## One final parity is unavoidable in mean

Let h be the first query with a nonzero Z coefficient on the common X=0 path. Before then the responses are all zero and the queries are X-only, so this location does not depend on y. Such a query must eventually occur because on X=0 both signs have positive probability.

* If h>F, then every X=0 input continues after F queries, giving the missing 3^(-F).
* If h<F, both answers to query h occur among X=0 inputs. Neither child can stop, by the F-equation bound at its corresponding y. Therefore the probability of continuing after h is at least 3^(-(h-1)), the lower bound on the common parent. This improves the summand at d=h by 2*3^(-h), more than the required 3^(-F).
* If h=F, both children again contain X=0 inputs. The first F-1 X-only equations allow a nonzero vector v. Every input with X=v reaches the common parent regardless of y, so every child that receives any such input must continue to separate it from its X=0 input. Thus the continuation probability after F is at least P(X=v) >=2*3^(-F).

Adding the required 3^(-F) to the scan bound proves optimality. The argument also shows that a deterministic mean-optimal tree cannot touch the identity register before the F-th mark-scan depth on the all-unmarked transcript, and in fact its first identity-bearing query there must occur after F. Independent randomization cannot improve a linear mean objective with zero error. The result prices exact sign under the independent reference, not exact magnitude, joint orientation, noisy observation, or actual prime data.

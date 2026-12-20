# Exact adaptive budget for the joint A4 surface likelihood

The [four-color joint count law](https://github.com/eliottcassidy2000/math/blob/190236d433d4fce008a1d122f27cfbe83a81ce3c/research/hadamard-gilbreath-a4-one-bit-orientation-genus-tradeoff.md) has two separate sufficient scores. [Gauss's known-orientability procedure](https://github.com/eliottcassidy2000/math/blob/32c3813b2cf130741c26986a5b1e07bd2e636ce2/research/gauss-a4-euler-characteristic-adaptive-sufficient-read.md) only needs the Euler score. If both scores must survive, the minimum expected cost under the independent reference law is exactly
[
  F + F,3^{-F}
]
binary face-local queries, and the optimal worst-case cost is 2F. Arbitrary predicates, adaptive order, and independent private randomization are allowed. Exactly recovering the pair of scores is the task, not just distinguishing a preselected pair of surfaces.

## The two scores and the construction

Write E,D,C for z=4,0,1, with reference probabilities 1/12,1/4,2/3. The two likelihood terms are proportional to
[
 L_{mathrm{Euler}}=prod_f (3,-1,0)(z_f),qquad
 L_{mathrm{orient}}=prod_f (1,1,-1/2)(z_f).
]
These are obtained by dividing the signed vectors v and w by the marginal vector u, with coefficients as in the joint law. Thus the number K of C-faces determines the orientation score; if K>0 the Euler score is zero, and otherwise the number of E-faces determines its signed magnitude.

Ask whether each face is C, for F bits. If at least one is C, stop. If none is C, ask on every face whether it is E. This recovers the full likelihood for every surface at the given F. The all-non-C branch has reference probability 3^(−F), yielding the stated expected cost.

## Lower bound

Fix a face i and fix every other face's exact letter. Feed their now-deterministic answers into any correct decision tree. Its branches at face i form a binary decision procedure on that face alone, and their number of queries is exactly the original procedure's number at i for this fixed exterior. If some other face is C, changing i between C and E still changes K, so every input must query it at least once. If no other face is C, all three outcomes at i give distinct score pairs: C changes K and makes the Euler score zero; E and D give different nonzero values. The mean query cost at i in this latter case is at least 4/3, since one of three letters can be a depth-one leaf and the most likely letter has reference probability 2/3. Independence of the reference law means the letter probabilities do not change on fixing the exterior. Averaging and summing gives
[
 sum_i ig(1+	frac13Pr(	ext{no other face is C})ig)=F+F3^{-F}.
]
Conditioning on the private seed gives the same bound for zero-error randomized strategies.

For the worst case, take any deterministic tree and adaptively answer each face's first query by keeping a nonempty subset of {E,D} that either still has two letters or whose transcript is shared with C. Such an answer always exists: if the first bit separates E and D, choose the one that shares C; otherwise keep the pair. On the eventual no-C word every face still needs a second question, because an alternative at that face alone changes one of the two scores. Thus 2F queries are necessary in the worst case. This exact reporting result is for the finite A4 face model, not for prime sequences.

# Torsion-shore return corrections in shortest signed-walk extinction

This extends the [fixed torsion quotient analysis](https://github.com/eliottcassidy2000/math/blob/130945613f42840b4ea8b7b9b5347ef5e2c337a2/research/erdos-gilbreath-fixed-quotient-shortest-word-torsion-concentration.md) and the [fixed exponent-four rank analysis](https://github.com/eliottcassidy2000/math/blob/0998de03289a860f40370c2c742fcecb3998dd98/research/erdos-gilbreath-exponent-four-shortest-word-shore-concentration.md). We count abstract signed walks, not raw or prime gap realizations.

Let G be a finite abelian 2-group, H=G[2], h=|H|, Q=G/H and q=|Q|. A listing is legal if at every step the translate by twice the step fixes the previous visited set. Anchored legal listings count the shortest single-forbidden extinction words. Let T denote their number and let λ(Q) be the mean number of nonzero order-two steps in a uniform anchored legal listing of Q. Work with Q fixed as h grows.

## First correction for arbitrary exponent

The unsplit count is B=T(Q)(h!)^q/h. To see anchoring without special cases, count all translates and then divide by hq. The full result is

    T(G)/B = 1 + 2 λ(Q)/(h−1) + O_q(h^−2).

At every change of shore the doubled hop is nonzero in G. Its translation cycles have even length, so the visited prefix has even size. Therefore every run, including the final run, is even. At departure from a partial shore, either the doubled hop lies in H and the remaining subset is a union of pairs, or it maps the shore to a different shore and fixes that subset as the translate of a known remaining subset. For a run that chooses 2u of 2v remaining sites, the fraction of choices is at most binom(v,u)/binom(2v,2u) in either case. This holds conditionally on all earlier choices, even if the previous remaining set lacked the new translation symmetry. Multiply over runs to get the same ordered-composition bound as in the exponent-four proof.

With one split and the small run of size two, the doubled hops during the interruption must fix the lone partial shore and then preserve its unordered marked pair. There is just one nonzero translation that does that. Hence the three runs are A B A with B unsplit. Collapse A to its large run; the two big runs A and B become adjacent in a legal quotient listing and their difference is a nonzero element killed by 2. The surrounding quotient transitions are preserved: replacing one endpoint by the other changes its double by zero. Conversely for each such adjacent quotient edge X→Y, either insert a tiny X after Y (X Y X), or a tiny Y before X (Y X Y). The marked pair must be a pair of the required translation, which occurs with probability (h/2)/binom(h,2)=1/(h−1). This gives exactly the stated first correction. All other schedules have relative weight O_q(h^−2), by the tail estimate below.

In particular λ(G) itself satisfies

    λ(G) = |G|−q−2 λ(Q)/(h−1) + O_q(h^−2).

Indeed every internal hop within a shore is nonzero of order two and every hop between distinct shores is not of order two. Thus the number of order-two steps of any legal listing is |G| minus its number of runs. The expected number of extra runs is the first correction plus O_q(h^−2), using the same weighted tail bound with a larger fixed schedule constant to absorb the run-count factor.

## Second correction for exponent four

Now assume exponent at most four, so Q is elementary abelian. For q≥2 the normalized count is

    T(G)/B = 1 + 2(q−1)/(h−1) + q(2q+1)/h² + O_q(h^−3).

A single split isolating four sites can contribute at order h^−2 only when the intervening doubled translations span rank one. Its pattern is A B A, with q−1 placements per unsplit schedule and two choices of small end. An invariant four-set has probability binom(h/2,2)/binom(h,4)=3/[(h−1)(h−3)]. Contribution: 6(q−1).

If one shore has three runs, only sizes 2,2,h−4 in some order matter at this order. When the small pairs are at opposite ends the pattern is A B A C A, with q−2 placements per unsplit schedule. Its pair conditions have joint probability h^−2+O(h^−3), since after deleting a pair only O(1) possible pairs of the other translation were lost. When the small runs are consecutive, the first two-element prefix (or suffix by reversal) is invariant under one nonzero translation. If only that same translation were used in the next interruption, the intervening shore would have to repeat, contrary to it being unsplit. A new translation therefore requires the four-set to contain the precise translate of the first pair. The conditional probability is O(h^−2) after already paying O(h^−1) for the first pair. Contribution: q−2.

If two shores each split, both must isolate a pair at this order. Both partial intervals force their own single doubled translation. Either the interruptions overlap as A B A B, with q−1 placements per unsplit schedule, or they are disjoint blocks A B A and C D C, with (q−2)(q−3)/2 placements. Each has four choices of small endpoints and leading probability h^−2: the selected pairs lie in separate shores. Contribution: 4(q−1)+2(q−2)(q−3).

For the normalized placement counts, regard each displayed pattern as one ordered block and freely permute with all untouched shores. For example A B A C A has q(q−1)(q−2)(q−2)! chronological placements among unanchored shore schedules, and the baseline is q!. Two disjoint displayed blocks have unordered block choice and hence the factor 1/2. The corrections sum to q(2q+1). If q=2, write h=2M and expand the first denominator to recover 1+1/M+3/M²+O(M^−3). If q=1 there are no splits and the count is exactly the unsplit count; the exponent-four formula for q≥2 does not use the disjoint-block polynomial outside its range.

## Tail estimates

Write h=2M. For a shore with run sizes 2u_1,...,2u_r use weights w_u=(2u)!/u!. The normalized bound is prod(w_{u_j})/w_M, as follows from the conditional binomial bound above. With a fixed constant c depending only on q, absorb the number of chronological schedules by c per extra run (up to the fixed q! factor). Put a(M,u)=w_u w_{M−u}/w_M≤1/binom(M,u). Let U_k(M) be the sum over ordered positive compositions with at least k extra runs, weighted by c per extra run and by the normalized product of w's. The full sum U_0(M) is bounded by the recurrence since c sum_{u=1}^{M−1}a(M,u)=O(1/M). For k≥1, peel the first part and use

    U_k(M) = c Σ_{u=1}^{M−1} a(M,u) U_{k−1}(M−u).

On u≤M/2 the induction contributes O(M^{−k+1}) times O(M^−1). On the other half the remaining size v=M−u is at least k, and the reciprocal-binomial sum for k≤v≤M/2 is O(M^−k). Thus for each fixed k the bound is O(M^−k), also after distributing k extras over the fixed number of shores. For two splits on one shore, when at least three pairs lie outside the largest run, group the two small runs into a single total v≥3. The largest run has size at least M/3, so v≤2M/3; summing a(M,v) times the bounded two-part sum at v gives O(M^−3). This justifies keeping exactly the finite patterns listed above.

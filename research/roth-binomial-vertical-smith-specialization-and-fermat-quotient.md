# Exactly when specialization changes the Roth binomial Smith profile

The [generic binomial vertical profile](https://github.com/eliottcassidy2000/absolute-shtuka/blob/394db9036440e5605b4134e8767bd8ef87158de8/research/roth-first-higher-witt-binomial-full-vertical-smith-profile.md) gives all Smith orders when both higher input marks are independent. The following computes what happens when those marks take actual values. This is the first higher *graded graph* of [Project 11's Roth input](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M05058.lean#L23-L31), not the terminal row intersection.

Let F=X^d−bY^d with p odd and p not dividing bd, take m=p(d−1), and work over a splitting residue field in a formal axis parameter y. Let u,v be the specialized first higher input digits. For each r^d=b (in the residue field), the normalized multiplier of the first graph relation on x=ry is

    G_r/y^m = db(u r^(−p)−v) + b q_p(b) y^p,
    q_p(b) = (b^(p−1)−1)/p mod p.

The expression for the carry on the branch is integral. The restriction of (F(X^p,Y^p)−F(X,Y)^p)/p to X=rY is computed first as a polynomial in R=r^d, then evaluate R=b **over the integers**: the value is exactly (b^p−b)/p. This computation does not require r itself to have an integer lift in the residue field.

## Exact specialization rule when u and v are nonzero

The diagonal entries have unit leading coefficient proportional to v, and the shifted entries have unit leading coefficient proportional to u. So every proper minor used in the generic alternating-cycle matching proof keeps its valuation after specialization: each has at most one determinant term. The *only possible change* is in the last Smith order.

If (u/v)^(d)=b^p, the unique root with r^p=u/v kills the constant coefficient on precisely one branch; otherwise none does. In the nonresonant case the full profile is unchanged. At resonance with q_p(b) nonzero the last order increases by exactly p, because only that one factor in the determinant is delayed and the next term is b q_p(b) y^p. At resonance with q_p(b)=0 the last slot is free: replace the final finite Smith order by infinity. The proper-minor argument still proves rank at least d−1. Both exceptional outcomes can occur while all proper minors retain their generic valuations.

When exactly one of u,v is zero, direct reading suffices. For u=0,v≠0 all orders are m. For v=0,u≠0 the shifted entries give a permutation matrix after extracting their valuations; if the remaining scalar diagonal is nonzero it costs m+p, and the sorted shift valuations still give the profile: factor the invertible matrix I+M_shift^(−1)M_diag provided p>max_i(i−σ(i)). This certainly holds at the source's large primes p>d. If both marks are zero, every order is m+p when q_p(b) is nonzero, and all slots are free otherwise.

## The actual integer-address test

For integers A,B prime to p, the first two Witt coordinates of A in W₂(Fp)=Z/p² are A mod p and (A−A^p)/p mod p, so u/(A mod p)=−q_p(A), and similarly for v and B. Here q_p is additive on products and extends to p-units in Q. On a branch whose slope is r=A/B mod p, the constant term above vanishes exactly when q_p(A/B)=0. That case gives (A/B)^(p−1)=1 mod p², not automatic from its mod-p slope. Evaluating the whole right-hand side at the actual *unit* y=B mod p yields

    b (B mod p)^p [q_p(b) − d q_p(A/B)]

before remultiplying by y^m. On that branch its vanishing is exactly p² dividing A^d−bB^d. Indeed the p-unit ratio (A/B)^d/b is 1 mod p and q_p(1+pz)=−z mod p. The formal vertical loss at y=0 and the actual graph-value digit at y=B are therefore two different observations of the same branch formula.

Examples: p=5,d=3,b=2 has q_5(2)=3 and r=3. Choosing u=3,v=1 gives last-order increase five and preserves all earlier slots. For p=11,d=3,b=3, q_11(3)=0 and r=9. Choosing u=9,v=1 gives exactly one free slot. For p=7,d=3,b=1, the same u=v=1 example has one free slot even though the form splits into three branches. None of these examples claims the corresponding pair meets all Roth hypotheses.

## Archive and scope

[Staged derivative-budget split](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3ba74305836a9bf1e9139b7417301d702948fd5d/sources/project11-bounded-grid-split-cutoffs-improve-grid-radius.md) motivated testing a budget change without moving the named rows. [Adaptive pivot charging](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/adaptive-pivot-charging) separates the global determinant from proper pivots. [Weighted elimination](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/weighted-elimination-marked-staircase.md) and the [absolute-shtuka problem docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) distinguish the local presentation from the nonvanishing/height problem. The [43 ledger](https://github.com/eliottcassidy2000/numerology/tree/main/43) was a cue from the bounded-grid example, not evidence. The [cubic norm graph's marked integral spectrum](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/nemenyi_binary_cubic_norm_fermat_mersenne_smith_packets_20261211.md) suggests looking for a single marked exceptional channel, not equating the graphs.

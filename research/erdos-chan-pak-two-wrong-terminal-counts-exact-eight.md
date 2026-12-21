# Eight adaptive reads are optimal for two wrong terminal counts

This closes the 8–9 bracket for the full integral Chan–Pak terminal register. [Heraclitus's nine-read construction](https://github.com/eliottcassidy2000/math/blob/28e2490f931605ad25aee0453e2b5e7897ebdee7/research/heraclitus-chan-pak-two-wrong-terminal-counts-nine-adaptive.md) used an unbalanced opening; a balanced one lets the final two probes identify the one surviving class. [Euclid's lower bound and fixed optimum](https://github.com/eliottcassidy2000/math/blob/93894a0d75e47abd7ae8b534d00e7cd5e4eb184d/research/euclid-chan-pak-terminal-register-exact-noisy-probe-budgets.md) are eight adaptive and ten fixed. Here eight suffice for n>=218. This is for the full four-coordinate register, not the subset realizable by actual tournaments.

## Model and usable probes

A register is (a,b,c_0,c_1) and its answer at a probe of parity e is aQ(w)+b floor(w/2)+c_e. Two registers have the same parity-e function exactly when their triples (a,b,c_e) are equal. Use the same one-mark family as in the linked results: w=2^(n−1)+2^j+e, 2<=j<=n−3. In the variable x=2^(j−1), the Q-coordinate relative to the baseline is α_e x−C/x, where α_e=1−e/2 and C=2^(n−4). Every nonzero difference of two parity functions therefore vanishes on at most two of these probes, by multiplying by x and taking the resulting polynomial of degree at most two. The function is zero as a polynomial only when the parity triples agree.

## Six balanced opening probes

Query j=2,3,5 in each parity. No three one-mark points of one parity are collinear. The three secant slopes in the even parity are disjoint from the three in the odd parity: the slopes are α_e+C/2^(j+k−2), with j+k−2 in {3,5,6}, and their cross-parity differences are nonzero for n>=218. Hence any four of the six opening probes are independent: a 3+1 split fixes a,b from the three points, and a 2+2 split fixes them by distinct secant slopes.

Interpolate from all four-subsets and retain every integral register matching at least four reports. There are at most 15 candidates. Label each by its remaining lie budget. If a candidate matches all six, it is unique, since a second candidate would match it on at least four independent probes. Otherwise budget is 0 or 1. **At most one candidate has budget 1**: two distinct candidates matching five would agree with one another on at least four opening reports. Call that possible singleton A.

## Spend the last two reads

If A does not exist, every surviving answer is truthful. Choose an unused parity-0 probe separating all distinct parity-0 functions; the answer identifies a group with one common parity-0 triple. One unused parity-1 probe then distinguishes all members by their distinct parity constants.

If A exists, it matches all three opening probes in one parity p, and exactly two in parity q=1−p. Read parity q next, separating all distinct parity-q functions. The group containing A is a singleton: matching A's parity-q function fixes (a,b,c_q), and changing c_p would lose all three opening p reports, exceeding two lies. If the new answer matches A, only A survives. Otherwise A uses its last lie, and all other survivors belong to the one group matching the new answer (possibly empty). Everyone now has zero lies left. There are two possibilities:

- If the group contains a candidate B with the *same parity-p function* as A, the group is a singleton. Indeed A's parity-p function matches all three opening p answers, and anyone else in B's group would have the same slopes as B and a different c_p, missing all three. A and B differ on parity q, so one more unused q probe separates them.
- Otherwise choose parity p for the last probe. Within the group the parity-p functions are distinct (different c_p), and none equals A's. Choose an unused probe separating all these functions. It determines the register.

In any branch the number of candidates is at most 15. To separate their distinct functions in a parity at most 2 binom(15,2)=210 probes are excluded by possible equalities; at most four more were already asked in that parity. The palette has n−4>=214 probes, and in a separation step at most three have already been asked in that parity: the seventh probe follows three; the eighth probe uses the opposite parity except in the singleton A/B case, where no equality is excluded since the two functions differ by a nonzero constant. Thus the claimed width is sufficient.

For completeness, the matching eight-read lower bound is Euclid's integral-kernel adversary. On any seven-read policy, give zero to its first five probes. Choose a nonzero integral vector in the common kernel of its first three forms and give its truthful answers to the last two. The resulting transcript is compatible with both the zero register and the nonzero one with at most two errors. Hence feedback saves exactly two reports relative to the fixed optimum of ten. No Hamilton-count coverage conclusion is implied.

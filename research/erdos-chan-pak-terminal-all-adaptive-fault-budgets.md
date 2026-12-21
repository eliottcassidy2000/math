# The exact adaptive Chan–Pak register budget for every fault count

For the full integral terminal register, t arbitrary wrong counts and s announced erasures need exactly
**max(2t+4, 3t+2)+s**
adaptive physical reports, for sufficiently large reduced-chain width. For t=0,1,2 this is 4,6,8 plus erasures; for t>=3 it is 3t+2 plus erasures. The [fixed comparator](https://github.com/eliottcassidy2000/math/blob/93894a0d75e47abd7ae8b534d00e7cd5e4eb184d/research/euclid-chan-pak-terminal-register-exact-noisy-probe-budgets.md) is max(2t+s+4,4t+2s+2). This statement is about the entire lattice of coefficients, not which coefficients can arise from tournaments.

## Parity-specific lower bound

Erase the first s attempts. Suppose fewer than 3t+2 further probes are allowed. Follow the all-zero answer path until at most t nonerased probes are left (pad a shorter algorithm if necessary). No more than 2t+1 reports have then been answered zero, so one parity has been queried at most t times. Choose a nonzero register changing only that parity's constant, and answer truthfully for it on the suffix. This transcript costs at most t errors for the changed register on the prefix, and at most t for zero on the suffix. This yields 3t+2+s, and [the integral common-kernel adversary](https://github.com/eliottcassidy2000/math/blob/93894a0d75e47abd7ae8b534d00e7cd5e4eb184d/research/euclid-chan-pak-terminal-register-exact-noisy-probe-budgets.md) yields 2t+4+s.

## Balanced initialization and the remaining-budget rule

Write a register as (a,b,c_0,c_1), with parity-e function aQ(w)+b floor(w/2)+c_e. Use the one-mark family from the linked fixed result. Its Q coordinate relative to the baseline is α_e x−C/x on a geometric sequence of positive x, with α_0=1, α_1=1/2, C=2^(n−4). Two distinct parity functions coincide on at most two of its points, since after multiplying their difference by x it is a nonzero quadratic or lower-degree polynomial. Choose the early exponents so even and odd secant slopes do not intersect. For example, if erasures are allowed, reserve j=2 through t+s+2 in each parity and take n>=2(t+s)+6. In that reserved prefix the difference of distinct powers in the secant correction C/2^(j+k−2) exceeds 1/2; equal powers still leave the half-unit baseline gap.

Obtain t+1 actual reports in each parity, replacing erased probes with unused ones in the corresponding parity. Every four opening readings with both parities represented identify a unique register: for a 3+1 split use strict concavity, and for 2+2 use secant separation. For t>=2 each viable register matches at least t+2 opening counts, so one can enumerate all candidates by mixed four-subsets. There are at most N=binom(2t+2,4). Let r(X) be the remaining error budget of candidate X.

Two candidates X,Y with different (a,b) can agree on at most three opening probes: each parity permits at most two coincidences and two in both would force a cross-parity secant equality. Their opening discrepancy counts sum to at least 2t−1, so r(X)+r(Y)<=1. If their slopes (a,b) agree, they cannot differ in both constants, since then they agree on none of the 2t+2 probes. If they differ in just one constant, at most t+1 opening reports are agreements, so r(X)+r(Y)<=t−1. These inequalities retain joint error compatibility that a separate error count for each parity would lose.

## Spend at most t further actual reports, t>=3

If any candidate has r>=2, every other candidate shares its slopes. No two candidates can differ in both constants. Therefore, if there is more than one candidate, all share one common constant and vary only in the other parity. Ask t probes of the varying parity, all distinct. Every pair differs on all t, whereas its combined remaining budget is at most t−1.

Otherwise every remaining budget is at most one. If there are no positive-budget candidates, two probes suffice: one parity separates function classes, and the other distinguishes the constants within the surviving class.

If there is a unique budget-one candidate A, choose a parity q where A matches no more opening reports than it does in the other parity p. If A matches a_q counts in q and a_p in p, then a_p+a_q=t+3. Any other candidate sharing its q function must have a different p constant, so matches at most a_q+(t+1−a_p)<=t+1 reports. It is not viable. Thus A is a singleton in parity q.

If there are several budget-one candidates, they share slopes and can vary in only one constant, belonging to parity q. In the other parity p they all match the same a_p counts. Their matches in q are disjoint sets of a_q=t+3−a_p counts, hence 2a_q<=t+1 and a_q<a_p. Every such candidate is again a singleton in parity q by the preceding argument.

Now query parity q, separating all distinct q functions. If the answer matches a budget-one candidate, that q group is a singleton. Any other surviving register has now spent its last error and has a different q function. Two more q probes, each separating all distinct functions, finish. Otherwise every remaining candidate has zero errors left (possibly several groups if a budget-one candidate disagreed on the new query). Query q again to separate groups and then the other parity to break ties within the selected group. This uses at most three further nonerased reports, hence at most t.

Every separating probe can be replaced after erasure by another unused one in the same parity. A sufficient width for the post-opening palette is n>=2 binom(N,2)+2t+s+10, since at most two probe inputs per distinct function pair are forbidden. For t=0,1 use the [clean and single-error banks](https://github.com/eliottcassidy2000/math/blob/93894a0d75e47abd7ae8b534d00e7cd5e4eb184d/research/euclid-chan-pak-terminal-register-exact-noisy-probe-budgets.md) or mixed four-subset interpolation after respectively four or six nonerased balanced reports. For t=2 use the [eight-probe decision rule](https://github.com/eliottcassidy2000/math/blob/2e44c8e1813189eb76f2fffe7f969b23905ffd51/research/erdos-chan-pak-two-wrong-terminal-counts-exact-eight.md) with replacements in the same parity. The balanced opening retains its mixed-four property as above. Erased attempts thus add exactly s, without a physical reread.

The saving comes from retaining the parity classes until their budgets are charged. It provides no new Hamilton-count coverage.

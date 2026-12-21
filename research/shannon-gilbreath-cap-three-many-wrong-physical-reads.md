# Arbitrarily many wrong physical reads: exact largest robust single-impulse bank at large dyadic horizon

Extend [one-error cap-three bank](./shannon-gilbreath-cap-three-one-wrong-physical-read.md). For T=2^h and e≥1 adversarial wrong reads (no rereads), a robust collection of retained cap-three boundary-spike impulses is a code in complemented label space C⊆[h] with pairwise distance
d(C,D)=2^|C|+2^|D|−2·2^|C∩D| ≥ 2e+1.
This criterion is necessary for adaptive reads as well as fixed ones, since any two radius-e balls whose full physical words intersect provide a common corrupted transcript. It is sufficient by reading all positions. The zero gate tape remains separately accepted by any matched impulse.

Let t=ceil(log₂(2e+1)) (so 2^(t−1)≤2e≤2^t−2); assume h≥3t. Then the exact largest guaranteed-survival impulse bank has
1+Σ_(c=t)^h binom(h,c) = 2^h−Σ_(c=0)^(t−1) binom(h,c)+1
elements. One canonical optimum is C=∅ plus every label of size ≥t. Thus e lies in dyadic plateaus, with the lost impulse count a degree-(t−1) polynomial in h.

## Proof

All size-at-least-t labels have pairwise distance ≥2^t, and their distances to ∅ are ≥2^t−1≥2e+1. They form the advertised code.

Put τ=2^t−2e, an even integer between 2 and 2^(t−1), and c0=ceil(log₂ τ). If |C|<c0 then its support size 2^|C| is strictly less than τ, in particular at most 2^(t−2)≤e. Any two such labels have distance at most 2e−2, so a code contains at most one of them. They include ∅, which has no conflict with the high layers.

If c0≤|C|<t, then C conflicts with *every* t-set D containing it: nested distance=2^t−2^|C|≤2e. Let L be the selected low labels in these layers, and U the union of their t-supersets, necessarily absent from the high portion of the code. For each layer c, double counting inclusion edges gives
|L_c| binom(h−c,t−c) ≤ |U| binom(t,c),
i.e. |L_c|/|U|≤binom(h,c)/binom(h,t).
Since h≥3t, the consecutive ratios binom(h,j−1)/binom(h,j)=j/(h−j+1) are less than 1/2 for j≤t. Thus Σ_(c<t)binom(h,c)/binom(h,t)<1; if L nonempty, |L|<|U|. Including any high-conflicting low label loses more high labels than it acquires. The optimum must include all high labels and exactly one of the tiny labels; empty is a valid choice.

This proof works under the more general explicit condition Σ_(c=c0)^(t−1) binom(h,c)<binom(h,t), which may hold considerably earlier than h=3t. The exact one-error result previously held already at h=2.

## Observability

A fixed bank consisting of every nonempty query subset S of size ≤t suffices to correct e lies on the canonical optimal set. Empty versus a high label differs on at least 2^t−1 queries. Nested high labels C⊂D differ on all queries consisting of a new element plus ≤t−1 elements of C; at least 2^t−1. Incomparable high labels differ on disjoint query families containing each of the two exclusive elements, at least 2^(t−1) in each family. Therefore the restricted minimum distance still exceeds 2e.

In the top-error case 2e=2^t−2, the fixed bound is sharp: for each t-set C its physical word differs from the label ∅ on exactly the 2^t−1 nonempty subsets of C. Every such site must be read to leave distance ≥2e+1. Taking the union about all t-sets forces every query degree 1 through t. For intermediate e the stated fixed budget is sufficient but not claimed optimal, and adaptivity has its own open frontier.

These are exact information-budget statements for the cap-three single-spike model, not an assertion of prime-gap independence or a proof of Gilbreath.

## Errors and announced erasures together

For e wrong reports and s announced erasures, the same full-word argument replaces 2e by d=2e+s (the usual mixed distance requirement d+1; an adversary can erase s distinguishing sites and split the rest between lies). Let t=ceil(log₂(d+1)), for d≥1, and h≥3t. If d=2^t−1, the optimal bank is exactly all |C|≥t, with no extra tiny label: τ=2^t−d=1, all smaller labels conflict with their t-supersets, and the upper-shadow proof applies. Otherwise τ≥2, the optimal count is 1+Σ_{c≥t} binom(h,c), as above. The tiny-label distance bound still holds because d≥2^{t−1}, so any two of them have distance ≤2^{t−1}−2≤d. Hence announced erasure at the end of a dyadic error band removes the last extra label before the next band. This is a precise integer plateau boundary for the robust survival count.

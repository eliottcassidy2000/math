# Repeated Klein-four secants: exact all-fault and state laws

[Nemenyi's physical-secant dictionary](https://github.com/eliottcassidy2000/math/blob/05085405a8d78ec9ec7931ff1a6e09a086938a5e/research/nemenyi-gilbreath-klein-four-secants-split-fault-frontier.md) separates the four observation labels into a one-mixed and a two-mixed palette. Allow repeats with independently faulty exact-integer answers. The budgets are:

| Palette | Fixed reads for distance d>=1 | Adaptive reads for t lies |
|---|---:|---:|
| Only x−y besides the two axes | ceil(3d/2) | 3t+2 |
| Both x−y and x+y besides the axes | ceil(4d/3) | 2t+2 |

Thus the observed one-lie split 5 versus 4 persists for all t. For both mixed reports the exact adaptive value from an arbitrary state is even simpler: with at least two live candidates, take the sum M of the two largest remaining lie allowances, add 1, and add **one more only if all four are alive and their allowances are equal**. At most one live candidate costs zero.

## Lower and upper bounds for the two-mixed state formula

Any two candidates with remaining allowances a,b require a+b+1 queries in the worst case. This is the stated M+1 lower bound. If all four have allowance t, no single available read is injective, and the adversary can first pick an answer preserving two candidates with allowance t each. That forces one further read beyond M+1.

Each mixed interval has exactly one merged pair, and their merged pairs are disjoint. Outside the all-equal state, at least one mixed interval does **not** merge a live pair of sum M. Otherwise both disjoint pairs would sum to M, and no cross-pair could exceed M, forcing equality of all four allowances. Choose an interval that does not merge a maximum pair. On any reply, every surviving maximum pair loses an allowance somewhere, so M drops by at least 1. If a successor is all-equal and all four live at allowance c, the reply class contained at most two candidates, so two old allowances were at least c+1. Thus old M was at least 2c+2, giving enough slack for the all-equal surcharge. In an all-equal state, either mixed query leads to a non-all-equal successor with M no larger (an answer outside all classes just decreases every allowance). These observations prove a one-step decrease of the displayed value and hence an optimal adaptive strategy.

## One-mixed state from the symmetric start

Restrict to any triple containing the merged diagonal pair. Every allowed report is binary there, so the majority adversary needs 3t+2: before the first candidate is eliminated, each answer spends at most one allowance; the two-candidate lower bound then supplies the remainder. Conversely repeat the mixed interval until at most two candidates remain, then use any separating query. With three or more live candidates, the sum of the three largest allowances drops at least one per step because no answer preserves more than two. Add 2 to that sum; on entry to a two-person state it dominates the required pair sum plus 1 with one unit to spare. This gives 3t+2 at the symmetric start, as in [the five-way full-secant argument](https://github.com/eliottcassidy2000/math/blob/d8b4aa47169d608d70faf64865eaa893dec3d6dc/research/erdos-gilbreath-five-way-repeated-secants-all-faults.md).

## Fixed banks

For the one-mixed palette the three-path pair bound is ceil(3d/2), attained by using the three types with multiplicities floor(d/2),ceil(d/2),ceil(d/2).

For the two-mixed palette, counts a,b,c,e must meet the four lower bounds a+c+e, b+c+e, a+b+c, a+b+e >= d. Summing yields 3(a+b+c+e)>=4d. For d=3h+r, take h of each type and then add no queries for r=0; one of each mixed type for r=1; one axis and one of each mixed type for r=2. This attains ceil(4d/3), proving the stated fixed budget.

These are independently faultable interval reads on a finite wheel fiber, not a result about permanently corrupted endpoints, consecutive primes, or distinct slots when t is large.

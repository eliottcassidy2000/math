# A single-layer interval compiler for sparse Gilbreath cooling

In the [sparse run experiment](https://github.com/eliottcassidy2000/abstract-structures/blob/789adc34c8aee383962edef58347207fefb108d9/abstract-concepts/gilbreath-sparse-run-extinction-through-16777216-prime-parity-tape.md), fix a parity tape of length n with a odd sites. Select k odd sites to raise from 1 to 3, leaving the rest at 1. Even sites are 0 except any named blockers at 2. The run recurrence there counts placements cooling by depth t in O(a k²) additions once individual run lifetimes have been computed. No run lifetimes are needed: a single depth-t Pascal layer plus diagonal prefix sums gives **O(n(1+popcount(t))+a k)** arithmetic operations for the same answer, or for every cardinality up to k. This includes fixed even blockers.

## Compile forbidden intervals without reconstructing runs

A depth-t output can be 3 exactly when all its t+1 ancestors are extreme (0 or 3) and the binomial parity sum of their fixed parities is odd. Indeed |x−y|=3 exactly at (0,3) or (3,0); once an interior value enters an ancestral interval it precludes a 3 at the apex. For a wholly extreme interval the fold is just a binary XOR with height scale 3. The all-extreme criterion for an odd parity apex also follows inductively, because the intermediate apex values of a wholly extreme interval stay extreme.

The parity vector on the full tape therefore suffices to compile all eligibility flags: apply F_2 translation factors (1+shift^(2^j)) for the one bits of t, shrinking the tape appropriately. Discard any window hitting a fixed 2 (one blocker prefix count suffices). For each remaining odd apex, record the ranks [l,r] of the first and last odd sites in its ancestral window. This is a nonempty interval in the ordered odd list; the output equals 3 iff every site in [l,r] was chosen. Counts of odd sites in prefixes give both ranks in O(1). Depth t≥n has no windows. Since a row with no 3 can never develop one under folding, avoiding these forbidden all-chosen intervals is exactly cooling by depth t.

Let h_i be the greatest left endpoint of any forbidden interval with right endpoint at most i, using zero if none. This can be built by a prefix maximum in one pass. A final chosen run ending at i is allowed iff its starting rank exceeds h_i. All other information about the forbidden intervals is already accounted for by the left-prefix count.

## Constant work per prefix/cardinality state

Let D(i,k) count allowed k-sets on ranks 1,…,i. Set D(−1,0)=D(0,0)=1 and D(−1,k)=D(0,k)=0 for k>0. With u=min(k,i−h_i), the exact recurrence is
```
D(i,k) = D(i−1,k) + Σ_(1≤j≤u) D(i−j−1,k−j).
```
The first term leaves i unchosen, and each summand chooses the last j sites and leaves their predecessor unchosen (except at the left edge). Windows crossing that predecessor cannot be all chosen. The sum runs along a diagonal, so maintain P(i,k)=D(i,k)+P(i−1,k−1), with P(−2,k)=0 and negative-cardinality terms zero. Then
```
D(i,k) = D(i−1,k) + P(i−2,k−1) − P(i−u−2,k−u−1).
```
Use P(−1,k)=D(−1,k) and the recurrence also at i=0 to initialize row zero. This takes constant arithmetic work per state, not constant bit complexity. The exact fixed-weight cooling probability is D(a,k)/binom(a,k). The recurrence and direct absolute-difference folding agreed on all subsets in 1,200 small generated tapes, including randomly placed fixed even blockers.

## Sharp dual: cheapest unweighted universal even blockers

If additional even blockers may be placed to force cooling by depth t **for every k-mark placement**, take the odd-apex physical windows containing at most k odd sites and not already hit by a fixed blocker. These are exactly the dangerous windows: their odd ranks can all be selected and the placement can be padded outside, as long as 0≤k≤a. A new blocker must hit every one of them. Restrict each window to its allowable even addresses; this is again an interval in their induced order. An empty interval rules out universal cooling by even blockers alone. Otherwise sorting by right endpoint and taking the rightmost allowed address of the earliest unsatisfied window is optimal: some address must be chosen in that window, and moving it to the right endpoint loses no interval with a later right endpoint. For equal-length physical windows the compiler can simply process the windows left to right. This gives an exact minimum number and the addresses, not merely a union bound on random blocker effects.

The reversal is the same as the [marked boundary compression](https://github.com/eliottcassidy2000/math/blob/6bc1b8f3998737e76989aed4181d878432469e51/research/gilbreath-fixed-parity-universal-shield-width-on-four-million-tape.md): name the forbidden windows first, then either count valid selections or hit the whole bad family. A prime-derived parity tape is a valid input, but a synthetic selection of its odd heights need not be the actual prime row. This gives no new all-prime cap or proof of the leading wall.

# Count a Pascal carrier digit by digit

Ramanujan's formula for upper rows d*p^a suggests counting the carrier for any digit pattern without visiting its ranks. The all-precision borrow recurrence yields a finite-state machine, with exactly one nonregular case.

Fix prime p, precision h and b=h-1. For a pair (j,u) read paired base-p digits from high to low, initially padding by zero. For fixed Pascal weights and retained bottom rank zero, [the preceding theorem](https://github.com/eliottcassidy2000/math/commit/01d206a53099907229e1de02183cbd1a7f2b387d) accepts u exactly if all downward surpluses are nonnegative:

    R_i = j_i - u_i + (p-1) sum_(s=1)^b R_(i+s).

For h=1 the language is a two-state digitwise test and the count is the product of (j_i+1). For p=2,h=2, the language is precisely the nonnegative running-balance test, with letter increments -1,0,+1. That case is not regular. In **every other case** with h>=2 the paired-digit language has a **minimal deterministic machine with h+2 states**.

## The machine

The active states are Z (the last b surpluses are zero) and A_1,...,A_b (exactly one of them is 1, of age 1 through b). There are also two absorbing states: dead and free. All states except dead accept if the word stops now. Use q=p-1 and write d=j_i-u_i, so -q<=d<=q. In Z use new surplus d; at any A_a use d+q. Negative kills. Zero ages the existing 1 (drops it if its age was b); 1 creates the age-one state, unless it overlaps a prior 1 still in the window, in which case all future letters are allowed. A new surplus at least 2 also allows every future letter.

For p>=3 the last assertion follows because any recent surplus at least 2 forces the next surplus at least 2 even at the smallest possible digit difference. Two recent ones force such a surplus. For p=2,b>=2, a recent surplus at least 2 forces the next at least one, leaving two consecutive positive entries, which sustain nonnegativity forever. If two ones in the last b entries are not consecutive, the first next entry is at least one, and at least one old entry survives in the window alongside it. The second next is also at least one. We again reach consecutive positives. This proves the state compression.

To see minimality on paired digits, each difference in [-q,q] is a legal letter. Reach A_1 with +1 and other ages by repeatedly using -q, which produces successively older surviving ones before eventually dropping to Z. Dead is reachable from Z by -1. Free is reachable by +2 when q>=2, or by +1 then 0 in the binary b>=2 case. Two distinct ages have different numbers of -q letters before they first reject, and both differ from Z (rejects on the first) and free (never rejects). Dead differs on the empty suffix. In the exceptional binary mod-4 case every nonnegative running balance is reachable and the number of subsequent -1 letters it tolerates distinguishes it, proving nonregularity.

## Exact count and ordered access

For a fixed j, take one count in Z and scan its digits. At each letter consider every possible digit of u, apply the transition, and add the old count to the destination. Ignore dead; the remaining count at the end is the number of forced ranks (including endpoints where present). The transitions for each state group into a constant number of intervals of candidate digits, so counting takes O(h) arbitrary-precision additions and multiplication by bounded digit multiplicities per input digit, and O(h) counters. It does not enumerate u. The same suffix counts give exact lexicographic unranking and uniform sampling of a forced rank by branching over its digits in order. In the binary mod-4 exception, retain the running balance as state, using at most the input length plus one active counters and quadratic time in digit count by direct DP.

This also gives a characterization without a prime-power upper row: no additional states or digit tests are required for several nonzero leading digits. For example, when p=3 and h=3 the machine has five states; input j=11 (base-three 102) retains ranks 0..11, whereas j=9 (100) also retains the whole 0..9 at this precision. At the lower precision h=2 the same two rows do not both force a full interval; thus the automaton's precision parameter matters. The single-row count is not a formula for the union of multiple marked rows without overlap accounting, and it does not optimize arbitrary weights.

## Checks

The machine counts matched explicit surplus enumeration on 3,385 rows (392,240 pairs u<=j), using p=2,3,5,7 with respectively 7,4,3,3 digits, and h=1 through 5. To replay, for each row scan the trial ranks u<=j by the displayed surplus recurrence; compare the number surviving to the state-count transitions. This is a count-level check in addition to the preceding all-precision proof of membership. For bibliographic context see [Granville on Kummer's carry rule](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/granville.pdf#page=1); the scope here is the fixed marked Pascal carrier, not a general arithmetic gluing theorem.

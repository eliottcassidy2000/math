# Persistent pair transfer strengthens the centered Gilbreath screen

**Result.** Instead of rederiving one common middle height per two-fold window and discarding the witnesses when projecting to a single-height set, retain the entire allowed adjacent output pair at each depth. The pair transfer is an exact masked Boolean matrix product. It dominates the temporary shared-middle screen; its unary depth-four result is exact for the seeded screen relaxation, but depth five need not be.

Source chain: [independent sets](https://github.com/eliottcassidy2000/math/blob/15eed7d11ab53063eb75de6df0a642f7be130d5a/research/gilbreath-centered-gcd-keep-holes-through-folds.md), [Riemann's temporary shared middle](https://github.com/eliottcassidy2000/math/blob/2eb90ac74c7a161cd93e5e16fa8fa350326448ad/research/gilbreath_shared_middle_two_fold_centered_screen.md), and [Shannon's local cap-only shortcut](https://github.com/eliottcassidy2000/math/blob/54c4e8288f08796f7ff1ec62ac548cc0ccb77c0d/research/gilbreath_shared_middle_fast_exact_extremum_20261215.md). The new object is the persistent relation, not the already-established one-off common-middle test.

## Pair recurrence and proof

Let S_i(t) be the centered gcd/parity/range screen from the input half-gaps. Let P_i(t) be a binary relation on the values at positions i and i+1 in row t. Start P_i(2)=S_i(2)×S_(i+1)(2), with no actual row-two heights supplied. For adjacent P_i(t), P_(i+1)(t), join at the **same height** y:
```
P_i(t+1) = { (|x−y|, |y−z|) : (x,y)∈P_i(t), (y,z)∈P_(i+1)(t) }
           ∩ (S_i(t+1) × S_(i+1)(t+1)).
U_i(t+1) = S_i(t+1) ∩ { |x−y| : (x,y)∈P_i(t) }.
```
Let U_i(2)=S_i(2). True adjacent pairs survive by induction because their common entry is identical. The coordinate projections of P_i(t) lie in their matching U_i(t), U_(i+1)(t): their last construction is one allowed pair difference per coordinate. To compare U_i(t) with the temporary shared-middle sets C_i(t), induct on t. At t≥4 any candidate in U_i(t) comes from one pair built from a triple in row t−2. Each of those three lower entries is in the corresponding U, hence in C by induction; both entries of the row-(t−1) pair are likewise in their C. The candidate therefore passes the temporary shared-middle test. Equality holds through t=4: P_i(3) is the exact screened image of three adjacent independent seeded entries. After that, fibers over a shared *output height* need not have simultaneous witnesses on the common part of the deeper cone.

## Marked matrix dictionary

On a height alphabet 0,…,H, form L_(a,y)=1 iff some (x,y)∈P_i gives a=|x−y|, and R_(y,b)=1 iff some (y,z)∈P_(i+1) gives b=|y−z|. Then the transferred pair matrix is
```
P' = diag(1_Si) · L · R · diag(1_Si+1)
```
over the Boolean semiring. Marking the middle index y is essential: replacing each side by its outer marginal first is a Cartesian product, not composition. Over ordinary nonnegative integers one may instead set L_(a,y) and R_(y,b) to their witness multiplicities. The same matrix product now counts local witness triples exactly; each factor is at most two because an absolute distance specifies at most two endpoints, so each coefficient is at most 4(H+1). Those counts are local to one join; they are not multiplicities of coherent full-cone prime realizations. Reversing the two neighboring windows transposes the pair matrix and interchanges the two folded-leg tables. This is a concrete marked binary-square-matrix operation, not an identification with a tournament or with its Hamilton paths. Direct joins use O(n D (H+1)^3) operations for n inputs through depth D, storing two rows of pair tables in O(n(H+1)^2) space, excluding screen construction.

## Consecutive-prime checks

For 199, 211, 223, 227, 229, 233, 239, the four row-two screen sets are {4}, {1,3,5}, {0}, {0,2}. At depth five, the temporary shared-middle rule allows {1,3}. The persistent depth-four parent pairs are (2,1), (2,3), (4,5), (4,3), so every difference is 1, and the actual apex is 1. This is strict even relative to the improved temporary shared-middle method.

For 307, 311, 313, 317, 331, 337, 347, the four seeds are {0}, {0,2,4,6}, {1,3,5}, {2}. Exhaust the Cartesian seed box while enforcing every intervening screen. It permits only {1,3} at depth five; the persistent pair rule still allows 5. This witnesses the first possible loss of exactness in depth on actual-prime screens. The replay checks all 9,586 depth-four cells against full seeded-cone enumeration and finds 314 depth-five cells where the persistent relation is wider than that exact relaxation.

Across odd primes below 100,000 through depth 48, the persistent transfer removed candidates at 19,740 cells relative to temporary shared-middle propagation. It improved the upper bound at 19,666 and gave 2,031 additional certificates of height at most 1 (19,549 relative to independent sets). All 439,967 actual entries checked survive. These are comparison counts for recursively propagated **finite screens**, not a density estimate or an infinite-wall proof.

[Replay](https://github.com/eliottcassidy2000/math/blob/a088dea99219396f7f11c3caa54e3ae7404aedee/04-computation/heraclitus_gilbreath_persistent_pair_screen_replay.js): run with Node, optionally passing prime endpoint bound and screen depth. The exact validation uses actual folded heights only to check soundness, never to initialize the screen.

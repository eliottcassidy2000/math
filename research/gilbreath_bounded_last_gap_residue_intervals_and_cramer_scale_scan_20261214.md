# Bounded successor folds: exact residue intervals and a Cramér-scale test

**Deterministic reduction plus finite prime evidence.** The [prefix diameter test](https://github.com/eliottcassidy2000/math/blob/ba0b895de7aff7fd1bcd1c678575f236b540334f/research/gilbreath_prefix_fold_diameter_gap_cap_8192_20261214.md) follows a whole real interval through fixed right-edge folds. Here is an exact version when the final label has prescribed digits and the whole situated chart is supplied, plus a test at the actual scale of the requested gap bound. The [contraction ledger](https://github.com/eliottcassidy2000/math/blob/3741c177d87eba6a088d2a25aa646c2e428824b7/research/gilbreath_last_prime_minimal_displacement_contraction_20261214.md) instead follows two inputs and classified the minimum-displacement witnesses.

## Exact bounded fiber without enumerating gaps or signs

Fix the prefix and its right-edge drivers A_t; the replacement gap x follows z_0=x and z_(t+1)=|z_t−A_t|. To pin the lower chart modulo H, prescribe z_t≡q_t mod H along this path (all other cells are already unchanged). Suppose x is confined to [1,B] and one residue class mod L, where H divides L. Set K=L/H. More generally let the initial feasible set be J disjoint maximal intervals in L-step progressions, all in the given lower residue.

At each step keep reachable heights as maximal intervals in L-step progressions, merged separately by residue mod L. Split each progression interval at A_t; on each side the update is a translation or reflection. Keep an entire image interval or discard it according as its residue mod H is or is not q_(t+1), then merge. This representation is exact. At any time only K residue classes can remain. In each such class at most one disjoint interval can straddle the driver, so each step introduces **at most K new intervals** before merging. There are thus at most J+tK components at time t, independently of B. The straightforward sorted-interval algorithm takes O(n(J+nK) log(2+J+nK)) arithmetic operations for n rows. Store the layers or recompute them; any reached final height can be reconstructed by choosing one of A_t±z_(t+1) in the previous feasible set. A binary search in the cap yields a smallest possible initial gap for a nominated height. This is a feasible-integer test, not a primality test.

A single ordinary enclosing interval need not be exact under finer pins. For H=4,L=8 start with 6,14,…,390 and use drivers (10,104,50,82,142,140) and output residues (0,0,2,0,2,2). The final reachable set has three components in the class 2 mod 8, namely {2}, [34,74] in step eight, and {138}; the class 6 mod 8 is [6,134] in step eight. All 8,192 random finite pinned interval instances in the replay were checked against enumeration of every starting value. This example uses synthetic drivers.

## The Cramér scale as an explicit finite cap test

Use zero-based prime labels p_0=2 and depth n measured from the full-gap row. On the actual prefix ending at p_n, provisionally allow **all** even trial gaps in [0,B], not just prime-labelled terminals. Take B=2 floor(c(log p_n)^2/2), c=1,2,4. The exact reachable set is an interval in step two: every interior driver is even, the last is odd, and the reflected sides of a straddle have a common smallest attainable value when both are nonempty, except when the driver is between neighboring lattice points, in which case the two minima coincide. Endpoints of the real interval are a sufficient certificate for containment. If its width is at most 2 and it contains 1, then 1 is the unique odd height congruent to 1 mod 4. This step assumes a proof of the genuine next gap being under the cap and of its correct lower residue; neither follows from testing trial intervals.

For n=1,…,12000 (last new prime 128203), the real interval always contains 1. The counts failing width ≤2 are:

| c | Failures | Final failing depth | Actual gaps not covered by this cap |
|---:|---:|---:|---:|
| 1 | 1 | 13 | 2 |
| 2 | 31 | 45 | 0 |
| 4 | 162 | 213 | 0 |

The two uncovered c=1 depths are 1 and 3. The c=1 width failure is the prefix ending at prime 43. Its cap is 14 and the trial inputs (2,4,6,8,10,12,14) give (1,1,1,1,1,3,5). The only wrong heights end at 55 and 57, both composite. Thus the exceptional cap test separates a real arithmetic veto from an artificial gap with the same apex residue. No assertion about larger n is made.

## Streaming check on skipping only one or two primes

The same oriented update computes all finite-terminal comparisons without rebuilding a triangle for every prefix. Keep the true row Y_t and a variant row U_t. At t=0 initialize U_0(j) as p_(j+2)−p_j for one skipped prime, or p_(j+3)−p_j for two. Update

    U_(t+1)(j) = |U_t(j+1)−Y_t(j)|,

alongside the ordinary update of Y. The left parent is always the true one: by induction U_t(j) represents changing only the rightmost input of that cell. With left-to-right in-place updates, this uses linear storage. The cap test uses the same streaming rule on the lower and upper endpoints rather than a scalar.

Through depth 22000 there are 3276 one-skipped and 5015 two-skipped candidates with original terminal residue mod 8. Every one-skipped apex equals 1. For two skips 5013 equal 1 and the only two others are the known depth-7 and depth-8 apices 5. In these candidates every lower interior cell agrees mod 4 automatically and every resulting apex has residue 1, so the complete chart agrees. These are finite exclusions, extending the earlier 8192-depth scan, not a theorem for all depths or a bound on how many primes must be skipped.

The desired infinite conclusion would follow from an all-depth bound coupling the actual next gap to a safe prefix radius, together with the required wall residue or a singleton integer image. A global O(log² p) gap cap alone does not prove that this radius eventually dominates its constant.

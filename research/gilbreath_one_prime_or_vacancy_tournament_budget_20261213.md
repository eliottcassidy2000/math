# One-prime exact OR bonuses have a tournament obstruction

In the [paired midpoint-switch model](https://github.com/eliottcassidy2000/abstract-structures/blob/0837fa8603fe4203d39234ac3cadcbed0a6ca323/concepts/cross-fold-seams/one-prime-parity-weight-optimal-copy-count.md), use m logical bits and require the exact number of vacant residues at one varying prime to be \(1+\mathbf 1[x\ne0]\). Require the union of all physical realizations to be admissible, so at least one residue is vacant on every setting. Let \(C_m\) be the minimum possible maximum number of midpoint switches tied to any one logical bit. Then
\[
\lceil m/2\rceil\le C_m\le m-2\qquad(m\ge4).
\]
In particular \(C_4=2,\ C_5=3\). The exact finite cover check below also gives \(C_6=4\). The same problem with a Boolean threshold on vacancy instead of exact counts is quite different: the disjointness used here is absent.

## A complete integer cost dictionary

A nonconstant, nonzero vacancy predicate of a residue is a subcube: a switch hitting it in one option imposes the opposite value of its bit. Remove the always-vacant residue, which is unique since the all-zero word has one vacancy. The other nonempty vacancy predicates partition the nonzero Boolean cube into disjoint subcubes; every subcube fixes at least one positive bit. For an arbitrary such partition let \(P_i,N_i\) count subcubes fixing bit i to 1 and 0, respectively. The exact cost vector of this partition is
\[
(\max(P_i,N_i))_{i=1}^m.
\]
Each physical switch has at most one useful residue for each polarity, giving the lower bound. For sufficiency pair opposite-polarity incidences arbitrarily for each bit, and match each left-over incidence to an already occupied dummy class. Use the two residue options to make the specified cube vacancy require that literal. The dummy can be reused across switches. The cited midpoint construction lifts both useful ends to one box, and its same proof works with a fixed occupied dummy. Use one permanent hole, one distinct residue per nonempty cube, and fill the remaining residues with fixed labels. A sufficiently large odd prime permits the four fixed labels per box to avoid all reserved classes. The dilation in the cited construction makes all other factors independent of the settings without sacrificing the common first difference row. This is a large-prime, unbounded-gap construction, not an assertion about a prescribed small prime or real prime frequencies.

More generally, for an integer target \(W=b+f\) with b specified permanently vacant classes, replace the partition by a multiset of subcubes covering each address exactly \(f(x)\) times; the same coordinatewise cost formula holds for a given multiset. The theorem about OR needs no extra agreement on which class is permanent.

## The singleton-owner tournament

For each coordinate i, let \(Q_i\) own the word of support \(\{i\}\). It fixes the positive set \(\{i\}\). For i≠j, at least one of \(Q_i,Q_j\) excludes the support \(\{i,j\}\), and thus fixes the other coordinate to zero. This costs at least \(\binom m2\) negative literals across the singleton owners, so the maximum is at least \(\lceil(m-1)/2\rceil\). If m is odd and the budget is exactly \((m-1)/2\), each pair uses one exclusion and each coordinate receives exactly \((m-1)/2\) exclusions. The exclusion matrix is now literally a regular tournament: put \(i\to j\) when \(Q_i\) fixes j to zero. All negative budgets are full. Therefore any additional cube is purely positive, and there can be at most one such cube because two would meet at the all-ones word.

A triple avoids all singleton owners exactly when its induced tournament is cyclic. A regular odd tournament has \(m(m^2-1)/24\) such triples, by subtracting \(\sum_i\binom{d^+(i)}2\) transitive triples from \(\binom m3\). For \(m\ge5\) more than one cyclic triple exists. An additional purely positive cube cannot cover two different cyclic triples: its positive mask would then have size at most two, and the word with precisely that mask is already covered by a singleton owner (or is the excluded zero word). Contradiction. This raises the odd lower bound by one. For even m the original pair count already gives \(m/2\).

The old [marked matrix-halves dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) explains the typed distinction: a general exclusion board may set both off-diagonal entries of a pair, but a saturated negative budget proves reversal-complementarity, rather than assuming it. The [July Gordian owner diagram](https://github.com/eliottcassidy2000/math/blob/f906faf3595b865ff890fd320c32d9df7556e8ba/01-canon/theorems/THM-2336-prime-target-gordian-owner-diagram-and-bypass-split.md) is a useful hostile control: that owner comparison has target-dependent ties, so it does not define the tournament obtained here by exact saturation. No topological claim is transferred.

## Upper bound and six-bit check

Encode a cube by (positive bitmask, negative bitmask), with bits numbered from zero. A four-bit partition with budget two is
\[
(1,2),(4,1),(8,7),(2,4),(7,0).
\]
Every new variable can be left free in all these cubes, then assigned its own cube fixing it to one and all previous variables to zero. This raises the old negative budgets by at most one and gives the bound m−2.

For an exact budget test, generate all pairs (p,n) with p≥1, p,n<2^m and p&n=0, and store the bitset of addresses they cover. Starting from all nonzero addresses, pick an uncovered address with the fewest eligible cubes. Eligible cubes are contained in the remaining set and their individual literal increments keep all \(2m\) counters within the budget. Branch on the cubes covering that address, removing their full bitsets and adding the increments. Return true exactly on reaching the empty remainder. This searches every disjoint subcube partition once through its deterministic pivot path; it has no heuristic pruning or cutoff in the certificate. At m=6, budget three, the exhaustive test visits 242,329 nonempty states (counting repeated visits as new nodes), and rejects. Budget four is already constructed by the four-bit seed and two appended variables. Independent explicit budget-four certificate:
\[
(1,2),(4,1),(8,5),(16,13),(32,31),(2,28),(11,16),(7,24),(19,0).
\]
Observable intermediate distinction: the equality condition at one prime induces an actual tournament on logical positions even before rebuilding any physical tape; the cyclic triple obstruction detects lost information in the vacancy count rather than in the first difference row. This proves no unrestricted prime-gap or Gilbreath statement.

# Complete erasure spectrum of the two parity-register residue-star bank

This completes the earlier [two-tier law](https://github.com/eliottcassidy2000/math/blob/7565dd5ed1fbcb82eb61cf074b861de9f3e5c201/research/littlewood-gilbreath-residue-star-parity-two-tier-erasure-bank.md). Same 16 reference charts, two named 3-bit even-parity registers and all distinct joint phase tuples.

Let lambda=e+1. For every feasible demand 1<=lambda<=7,381,125, the **exact** minimum bank size is

    B(lambda)=16 lambda + 8 max(lambda, 2lambda-81, 4lambda-55053)
              +16 max(0,lambda-2433186).

Demand above 7,381,125 is impossible. At maximum protection the optimum is 433,020,600. The slope changes 24 -> 32 -> 48 -> 64 at lambda=81,27486,2433186 respectively. The extra construction transition at lambda=1216593 does not change the slope.

## Exact inventory by outside support

Fix one odd block word; classify all leaf tuples by the number j of named coordinates fixed in the *other* block. A tuple eligible for a tape with only this violation necessarily fully fixes the odd block and fixes the other block consistently with an even word. If j=0 there are 81 tuples, serving all four even completions; if j=1, there are 9135 for each of 6 signed literals, each serving two; for j>=2 a tuple serves at most one. These are the earlier paper's incidence charges.

For each fixed pair of outside coordinates and specified values, the four even outside reference words have mismatch counts 0,1,1,2 because projection onto those two coordinates is bijective. The fixed odd inner block has distances 1,1,1,3. Before excluding tuples using fewer than both outer coordinates, there are

    (1*2*2*3)^3 * (3*4*4*5) = 414720.

Deduct 81+2*9135 to obtain 396369 distinct tuples fixing precisely that pair. Every such pair corresponds to one even and one odd completion of the outside block. For each even completion, there are three pairs of outside coordinates, so the full j<=2 bank covers each even or odd completion

    P=81+3*9135+3*396369 = 1216593

times. The remaining eligible tuples for any even completion have all three outside coordinates fixed and serve that tape alone. Their exact count is 7381125-P=6164532, by the full eligible count.

## Lower bound

Center tuples require 16 lambda for the reference words. The eight groups of tapes with exactly one named odd block word have disjoint eligible tuple sets. Within any group, a bank of L tuples covers at most 4 per j=0, 2 per j=1, 1 per j>=2, with only 81 of the first tier and 6*9135 of the second available. Thus L>=max(lambda,2lambda-81,4lambda-55053), by the three incidence inequalities.

The 16 double-odd tapes have disjoint extra eligible tuple sets outside the preceding groups; indeed a tuple serving a double-odd tape but no single-odd tape necessarily fixes both blocks completely, to those two odd patterns. Each double-odd tape can receive at most 2P hits from all single-odd-group tuples, exactly P from each of its two odd blocks; those are all j<=2 patterns compatible with it. It therefore needs at least max(0,lambda-2P) additional, tape-specific tuples. All these obligations are disjoint, proving the displayed formula.

## Matching construction at all demands

Choose lambda center tuples per reference. Use the previous two-tier construction up to lambda=27486. For each group this covers each even or odd outside completion uniformly lambda times. Beyond that point keep all j<=1 tuples. For each of the three pairs of outside coordinates, independently choose the same number (at most 396369) of exact-pair tuples for each of the four assignments to that pair. Because each even or odd outside word projects to one assignment on this pair, this supplies uniform increments, at cost four tuples per increment. Split lambda-27486 among the three pairs, up to total 3*396369, reaching P. For lambda>P, keep the entire j<=2 inventory, then choose lambda-P of the exact j=3 even-specific tuples per even completion (feasible through maximum protection). This again costs four per increment but no longer serves a double-odd tape.

Thus the construction supplies at least min(lambda,P) hits per odd block on every double-odd tape. It meets their demand automatically until lambda=2P. Above that, add lambda-2P exact double-odd tuples per tape. Such tuples are available in sufficient number: total eligible for a double-odd tape is 12582912, of which 2P serve a single-odd tape, the rest 10149726 are double-specific. Even at maximum lambda this exceeds the needed lambda-2P=4947939. The constructed bank meets all lower bounds simultaneously.

The phases can be literal CRT residue tuples through the previous local admissibility construction, but no consecutive-prime occurrence is claimed.

## Three distinct archival moves

- [August THM-3413 strength-k toggle filtration](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/01-canon/theorems/THM-3413-strength-k-orthogonal-array-toggle-filtration-and-high-minor-converse.md): exact lower projections of parity halfcubes motivate using both uniform two-coordinate marginals before revealing the third coordinate.
- [November Moore pentagon leave 20/640](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/05-knowledge/results/moore_pentagon_leave_20_640_20261130/README.md): retain unmatched coordinate words after exhausting pairs; here all first two outer layers leave a unique even/odd completion capacity.
- [S197 independent source-signature audit](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/session197/source-signature/audit/REPORT.md): piecewise resource inequalities require a genuine physical attaining recipe, not just the positive slack relaxation. Here the same inventory-realizing recipe matches every branch of the lower envelope.

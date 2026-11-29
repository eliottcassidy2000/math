# A triangle-free 752,545-square chart and 27-strip resilience of full sheet transport

**FINITE-EXACT.** Begin at the inherited 778,686-square chart, with all 3,250 cycle labels, 92,625 disjoint pairs and no disjoint triple. A sequence of reciprocal matching trades reaches **752,545** squares. All installed boards have the same degrees and no triangles, and closed branch walks induce the full symmetric group on the 56 sheets throughout. Separate checkpoint scores are 766,153 and 753,553. Some individual trades increase the square count. Keeping successive record boards gives a decreasing sequence of simultaneous reciprocal trades. The endpoint is given as a shift table and one transposition, so its census can be reproduced without the search. [Inherited chart and fixed-host interpretation](../moore_square_trades_20261129/README.md) · [Complete shift table](twist_backbone.txt) · [Independent direct census](check_twist.py)

On a second chart with **753,099** squares, full symmetric transport survives erasing or replacing any 27 strip matchings. Exactly 28 strip changes can remove it. Thus the required primitive sheet action can persist under a substantial family of trades while the distance to zero squares remains large. [28-transposition certificate](contact_twists.txt) · [Verifier](robust_transport.py)

**Two final trades.** Removing the exceptional transposition from the 752,545 chart gives its cyclic backbone with **752,528** squares. To keep full \(S_{56}\), instead install the rank-zero coprime transposition of rows 0 and 19 on strip \((5,51)\) and restore the original translation on \((25,56)\). These strips have disjoint ends, so no triangle can use contacts in both. Both return witnesses coexist before removing the old twist. The resulting board has 752,538 squares; its return words give rotation 39 and the transposition \((5,42)\) followed by rotation 25. One pinned single-strip sweep gains a further square, leaving **752,537** with full symmetric transport. The binary matrix checker enumerates all two-step multiplicities to verify each endpoint. From this directory the following uses the previous packet's solvers.

~~~sh
prev=../moore_square_trades_20261129
python3 -B "$prev/count_shifts.py" twist_backbone.txt
python3 -B "$prev/primitive_chart.py" twist_backbone.txt --seed /tmp/moore-new-twist.board
c++ -O3 -std=c++17 "$prev/strip_descent.cpp" -o /tmp/pinned-strips
/tmp/pinned-strips 0 /tmp/moore-last-twist.board 0 /tmp/moore-new-twist.board 1 5 51
python3 -B "$prev/primitive_chart.py" twist_backbone.txt --check /tmp/moore-last-twist.board
~~~

## A local price formula with one nonlinear matching

Use the rooted reciprocal chart with 57 branches, each with 56 sheets. Write the cyclic matching from branch \(i\) to \(j\) as \(x\mapsto x+a_{ij}\) modulo 56. On the single strip \(u=25,v=56\), interchange the inputs \(0,h\) with \(h=11\), respecting the inverse matching. Write \(c_a\) for the number of three-step routes on distinct branches from \(u\) to \(v\) that have total phase \(a\). For a triangle-free cyclic input, the altered chart is triangle-free precisely when no two-step route from \(u\) to \(v\) has phase \(a_{uv}+h\) or \(a_{uv}-h\). Its physical square count is
\[
   Q_{\mathrm{cyclic}}+c_{a_{uv}+h}+c_{a_{uv}-h}-2c_{a_{uv}}.
\]
Every affected square uses one of the two altered contacts and one three-step route on other strips. No triangle or square can use both contacts. No short cycle visits a branch twice, since an immediate reversal of a branch step retraces its unique physical matching.

Fix the three strips on each of the walks \((0,1,2,0)\) and \((0,25,56,0)\). In addition to the ordinary triangle exclusions, a move incident to 25 or 56 must exclude the two phases that create a triangle with the exceptional strip. The fixed walks induce rotation by 39 and rotation by 22 after swapping 44 with 55. Rotations together with this transposition generate \(S_{56}\).

The search maintains every two-step and three-step phase count. Moving one strip changes only routes containing it, so each such old phase can be removed and its replacement inserted. A feasible single-strip phase has square price equal to its number of cyclic three-step routes. The exceptional correction scores the nonlinear board after each move. The first program perturbs and descends from retained boards. The second samples candidate strips and temporarily freezes recent changes. The two-step exclusions certify every board installed in either search.

From this directory run

~~~sh
c++ -O3 -std=c++17 contact_basin.cpp -o /tmp/contact-basin
c++ -O3 -std=c++17 contact_tabu.cpp -o /tmp/contact-tabu
/tmp/contact-basin ../moore_square_trades_20261129/shifts_778680.txt 5 1800 /tmp/contact-stage1.txt twist
/tmp/contact-tabu /tmp/contact-stage1.txt 13 140 /tmp/contact-stage2.txt
/tmp/contact-tabu /tmp/contact-stage2.txt 163 350 /tmp/contact-stage3.txt
cmp /tmp/contact-stage3.txt twist_backbone.txt
python3 -B check_twist.py twist_backbone.txt
python3 -B robust_transport.py
~~~

## Exactly 28 strip changes to destroy the full return group

**PROVED, using the finite-exact certificate above.** The 28 exceptional strips are a matching on the 57 branch labels. Each has one transposition of source sheets differing by a step coprime to 56, followed by its old translation. A triangle sees at most one such strip. All 27 additional transpositions can therefore be installed one at a time without creating any triangle: for each, the two new displacements pass the previous two-step test on the underlying cyclic chart. Their complement contains 28 edge-disjoint branch triangles whose total translations are generators of the cyclic group.

Delete any 27 arbitrary strips. At least one generator triangle survives, as does at least one exceptional strip. After removing the whole exceptional matching and the 27 deleted strips, any two branches still have a common neighbor: at most two of their 55 potential intermediates are eliminated by the exceptional matching and at most 27 by the erased strips. All these surviving paths are pure translations. Transporting the surviving generator to an arbitrary root gives all rotations there. Completing the surviving exceptional edge with a pure return route gives a rotation composed with a transposition of coprime step. Transporting to the same root by a pure path preserves that step, and removing the rotation isolates the transposition. Its rotation conjugates generate all permutations. Any replacements of the erased matchings still contain these surviving generator walks. Conversely, undoing exactly the 28 transpositions leaves only rotations. Thus 28 is the exact replacement distance to a proper sheet-transport subgroup in this certificate.

## An obstruction to simultaneous changes on branch-disjoint strips

**PROVED.** Consider simultaneous translation changes on a matching of branch pairs in a triangle-free cyclic chart. A triangle intersects at most one changed strip, so legality can be tested separately. A square intersects at most two, and two such edges must be opposite. Consequently the change in the number of zero-phase base squares is exactly
\[
 \sum_{e\in M}d_e+\sum_{\{e,f\}\subset M}b_{ef}.
\]
Here \(d_e\) is the difference of three-step prices for one strip. For \(b_{ef}\), take the two quadrilaterals with \(e,f\) opposite. For each quad, evaluate the indicator of zero phase with both changes, subtract the two singly changed values and add the unchanged value. Their sum is \(b_{ef}\ge-4\). Multiply the result by 56 for physical squares. The requirement of disjoint branch ends ensures that this quadratic formula works for arbitrarily many strips.

**FINITE-EXACT.** At the inherited **778,680** cyclic chart, no strictly improving trade changes at most **seven** strips with pairwise disjoint branch ends, regardless of the chosen phases. For a minimal improving set of size at most \(r\), removing any move \(e\) leaves nonnegative total cost. Hence \(d_e+\sum_{f\ne e}b_{ef}<0\). Discard all moves of cost \(d_e\ge4(r-1)\), and repeatedly drop a surviving move if even its \(r-1\) most favorable remaining partners cannot make that marginal negative. The support of a minimal improvement must be connected through negative pair interactions. Otherwise a component has negative cost on its own. The checker enumerates these connected branch-disjoint supports by growing from their least indexed vertex. At ranks four, five, six and seven the respective surviving candidate counts are 0, 80, 191 and 364. At rank seven it visits 3,040,723 partial supports. The certificate covers translation phases on a fixed board.

~~~sh
c++ -O3 -std=c++17 matching_trade.cpp -o /tmp/contact-matchings
/tmp/contact-matchings ../moore_square_trades_20261129/shifts_778680.txt 7 /tmp/contact-terminal.txt
~~~

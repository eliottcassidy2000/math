# Darby's actual Γ graph has edges of infinite triangle codegree and unbounded ordinal link rank

This tests the bounded-codegree split route on the published [Darby Γ coloring, Definition 3.5](https://doi.org/10.1006/jctb.1999.1903) on G_(ω³), rather than only on the abstract marked words. Use the [verified triangle lift on the actual host](https://github.com/eliottcassidy2000/math/commit/cb7ad4bf7ffc8e8e7a044a51265447bc3c187b0a). It does not answer whether some other finite edge palette works, and makes no claim about Schipperus's different witness beyond this named Darby model.

Write a≺b for smaller first label. In a Γ-edge a≺b, the earlier sequence begins and ends the merged schedule, so
```
min a < min b ≤ max b < max a.
```
In particular each vertex has finitely many forward neighbors in this order: their coordinates all belong to its finite open numerical interval. This alone supplies no uniform chromatic bound on the forward links.

## Every triangle immediately gives an edge of infinite codegree

Let a≺b≺c be any actual Γ triangle. The last coordinate of a is after all coordinates of b and c. The residual rank immediately before that coordinate is 1, so any sufficiently large replacement label finishes the sequence, preserving membership in G_(ω³). Only the final coordinate was changed; it remains a terminal box. On both incident edges it is still in the last exterior run and no mark or order in the required interior runs changed. The modified a is therefore another common neighbor of b and c, for every replacement label above the old last coordinate.

Consequently the actual Darby witness fails the hypothesis of uniform triangle codegree three (indeed of finite triangle codegree), and finite induced subgraphs already display arbitrarily high codegree. These common neighbors are independent since Darby's Γ has no K₄. This rules out applying the [bounded-codegree cuff-forest sufficient test](https://github.com/eliottcassidy2000/math/commit/9afed4adcedd854d9d31a5802066cc31fc8886cd) as a blanket criterion to this graph, not every palette or every local way of selecting cuffs.

## An exact finite description of the infinite link of a fixed edge

Fix an edge b≺c and let K=max b. Any common neighbor not earlier than b lies strictly inside the interval of b, so only finitely many such words need to be checked. Every earlier common neighbor a has max a>K. For each candidate prefix p of a consisting of its coordinates ≤K, there are three tests:
1. p is a legal nonterminal prefix of G_(ω³), with positive residual rank β(p).
2. Its coordinates avoid those of b and c.
3. In the two merged schedules with b and c, append one formal box to p at an index >K and test the Γ pattern and its interior marks.

Condition 3 does not pretend the one-box word itself is a valid host vertex. It works because all actual future labels of a are above both fixed words, hence are in the same final exterior run, which always has the terminal box. No other run gains a future mark. Prefix-state marks in p are determined by the usual ordinal countdown and do not change when a valid continuation is appended.

For a passing p, **every** tail in G_β(p) starting above K gives a common neighbor, and none from a failing p does. The tails have lexicographic type ω^β(p) by Darby's representation theorem: dropping finitely many first-label branches from a positive residual leaves the same additive-principal order type. Thus the infinite earlier part of the link is an exact finite ordinal sum of these powers. Order the candidate p lexicographically, treating its stop as larger than any label ≤K (so a strict longer prefix precedes the shorter prefix's high-tail piece). This orders the tail pieces exactly as the final vertices. Append the finitely many later common neighbors. For example a link is infinite exactly when at least one prefix passes the three tests.

## The link ranks are cofinal below the target ordinal

In the lifted triangle schedule, the first outer selector of a can be chosen as large as desired; it opens that many ω² blocks. The first two are used for the marked setup and itinerary. The final exterior a-box batch, wholly after b and c, finishes any remaining blocks. Hence for every k≥1, choose the first selector large enough that after the last label of b there still remain at least k whole unopened ω² blocks of a. The accepted prefix just described then has β(p)≥ω²·k, and the edge {b,c} has an independent common-neighbor subset of order type at least ω^(ω²·k). These lower bounds are cofinal in ω^(ω³).

For each *fixed* edge every accepted p starts at a fixed finite integer and its residual remains strictly below ω³; there are only finitely many p. Its entire link therefore still has order type strictly below ω^(ω³). The distinction is a cofinal family of ranks on different edges, not a single full-rank triangle link.

This is an exact computation of what the outer interface permits in the actual witness. The remaining [#592](https://www.erdosproblems.com/592) question is not settled: an unbounded triangle link does not by itself force a monochromatic triangle for every finite edge palette.

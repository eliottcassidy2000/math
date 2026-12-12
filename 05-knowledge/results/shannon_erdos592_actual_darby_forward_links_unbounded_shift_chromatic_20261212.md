# Every finite shift graph occurs inside a single actual Darby forward link

2026-12-12. This completes the lifting test left open in [Euclid's two-shift projection](https://github.com/eliottcassidy2000/math/commit/c40356573cfd7a5a58d843e6a64e5dc55958972e). In the actual Darby Γ₁ graph on G_(ω³), for every s there is ONE vertex A whose forward link contains an induced copy of the shift graph on the increasing pairs (i,j), 1≤i<j≤s. In particular the finite forward links have unbounded chromatic number. The result does not rule out arbitrary finite triangle-free edge palettes on Γ₁.

## Marking the outer word

Use the conventions of [the legal three-vertex lift](https://github.com/eliottcassidy2000/math/commit/cb7ad4bf7ffc8e8e7a044a51265447bc3c187b0a): a completed ω² block gives a box, a nonfinal completed ω countdown inside an ω² block gives a triangle, and all steps strictly within the finite countdown are ordinary. We use one A triangle with two long ordinary stretches, no other marks between the chosen left and right gaps, and an A box in each exterior. A can do this inside one active ω² block with at least two ω countdowns, after an initial complete block. The left and right countdown selectors open more than enough ordinary positions. Any spare countdown steps are spent outside the designated gaps, and the first countdown ends at the triangle. All numerical labels are generated in merged order, not fitted inside a previously fixed A: after each step take a fresh larger integer, withholding a vertex whenever the schedule pauses it. Thus every chosen gap can hold any finite packet before the next A label is selected.

Choose s named gaps L₁<⋯<L_s in the left ordinary stretch. Choose 2s further distinct gaps on the right, ordered
```
R_s < R'_s < ⋯ < R_1 < R'_1.
```
Between any two successive named gaps put at least one A label. The four A-gaps of the forward neighbor B_(i,j) will be L_i,L_j,R_j,R'_j. Between its first and second gaps, and between its third and fourth, A contributes just ordinary labels. Between its second and third is the one A triangle and no box.

## Program every left meeting at once

At L_j, collect all incoming vertices X=B_(i,j) and all outgoing vertices Y=B_(j,k). Use the following seven consecutive batches. Within a batch, run its finitely many vertices one at a time; a missing family contributes nothing.
```
all X: finish padding and prepare an ordinary–triangle–ordinary itinerary
all Y: first full ω² block, with their top selectors
all X: one ordinary label
all Y: second full ω² block
all X: one triangle label
all Y: third full ω² block
all X: one ordinary label
```
For each X, the preparation finishes a whole additional ω² block (a box in its second A-gap), then opens a fresh active block with at least two ω countdowns for the prescribed three labels. Open the first countdown and spend all but two steps before the first Y batch; the next step is ordinary and the following step is its triangle. The third prescribed label opens the next countdown and is ordinary. Each Y has enough ω² blocks, because its top selector can be chosen larger than ten when it first appears. Its three full blocks all lie in the same first A-gap, but will be separated by the prescribed three X labels when projected to any particular X,Y pair.

At R_j each B_(i,j) finishes the active ω² block from L_j and hence contributes a box. At R'_j it completes all remaining ω² blocks and terminates, also with a box. Extra blocks selected far earlier simply increase this last finite batch. The four required boxes of each B_(i,j) relative to A have now been verified, as have both exterior A boxes and all the interior A mark conditions. This also works at the first and last named left gaps where only one family is present.

## Check the induced graph

For X=B_(i,j) and Y=B_(j,k), i<j<k, Y starts after X. The projection reads
```
X(box)  Y(box)  X(ordinary)  Y(box)  X(triangle)  Y(box)
        X(ordinary)  Y(box)  X(box).
```
Indeed Y's fourth run consists of everything at L_k,R_k,R'_k, with at least one box there and no intervening X coordinates. All three precede R_j because k>j and the right gaps are ordered in reverse. This is an actual Γ₁ edge, not just an abstract gap edge. The necessary nesting-and-touch condition from Euclid, applied to the four named gaps, eliminates every other pair: right touches are impossible because no R'_k equals an R_j, and a left touch is precisely the equality of the inner first index and outer second index. Equal first indices cannot be adjacent since the inner first gap would lie strictly before the required central interval. Thus the copy is induced.

The shift graph needs exactly ceil(log₂ s) colors: in any proper coloring, the sets of colors on outgoing pairs for the indices 1,…,s are all distinct, because the color of (i,j) occurs in i's set but not in j's. The highest-differing-bit coloring gives the matching upper bound. Therefore the log lower bound here grows without bound on the actual host, not just on the abstract gap model.

For Erdős #592, this closes a specific sufficient criterion (uniform forward-link colorability), not the triangle partition question. A finite edge palette can in principle use the colors on internal edges independently of the colors on the spokes from A. The next test is to track those internal colors jointly across several overlapping copies, rather than coloring each forward link as a separate graph.

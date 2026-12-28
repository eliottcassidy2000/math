# Eight vertices are necessary and sufficient for nonsplitting converse

For an oriented graph (no antiparallel pairs), a reverser is a permutation sending the graph to its converse. A self-converse graph need not have an involutory reverser. The first possible order is eight. Moreover, the leading single-long-cycle terms (one 3-cycle or one 4-cycle, the rest fixed or transposed) in the twisted Burnside sum come entirely from classes that do have an involutory reverser. This answers the follow-up to [the fixed-point window](https://github.com/eliottcassidy2000/math/blob/f819b1b044611c148ecdbdbcccb9ce25362e1765/research/lagrange-oriented-converse-fixed-point-window.md) in [the first-correction discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1798451693365609).

## A single 4-cycle always admits replacement by a reflection

Suppose a reverser p acts by i→i+1 on a four-cycle (indices mod 4) and otherwise by a permutation σ of order dividing two. Let s(u,v) be +1 for an arc u→v, −1 for the opposite, and 0 for an absent edge. Replace the shift by i→1−i while keeping σ elsewhere. This is an involution and still reverses every edge:

- For a cross pair (i,v), the new images (1−i,σv) are exactly the images by p^(1−2i), an odd power.
- Opposite pairs within the four-cycle are absent: p² preserves the orientation and swaps the endpoints.
- For an adjacent pair (i,i+1), shifting it by −2i preserves the sign and gives (−i,1−i); swapping those endpoints gives exactly the proposed images and reverses the sign.
- Outside the four-cycle the map agrees with p.

A reverser with just a 3-cycle besides transpositions and fixed vertices can instead be cubed. More generally, any reverser of order twice an odd number has an odd power that is an involution; if the order is odd, the graph has no arcs and any involution suffices when at least two vertices are present (the identity suffices in order one). At order at most seven, a permutation whose order is divisible by four has only one 4-cycle. Cubing first, if necessary, removes the possible extraneous 3-cycle. Thus all self-converse oriented graphs on at most seven vertices have a reversing involution in the sense that the square of the permutation is the identity.

## An eight-vertex witness

Take vertices in Z/8 and undirected support C₈². For g=1,2, orient {i,i+g} forward from i if i is even and backward if i is odd. All other pairs are absent. Translation by one reverses the graph.

Any reverser preserves the support. Support edges of gap one have two common neighbors, while gap-two edges have one. Therefore every support automorphism preserves the named 8-cycle of gap-one edges and is a rotation or reflection. A rotation i→i+c reverses exactly when c is odd, and then has order eight. A reflection i→c−i reverses the g-edges exactly when c≡g mod 2: its sign ratio is −(−1)^(c−g). It cannot reverse both gap types. This proves nonsplitting without any enumeration. Adding isolated vertices gives examples at all larger orders.

## Finite check on reversing profiles

Enumerating all ternary choices on free signed edge orbits, then testing all 764 permutations of order dividing two, gives at order eight:
- a fixed 8-cycle reverser: 27 boards, 8 with no involutory reverser;
- a fixed pair of 4-cycles: 729 boards, 192 with no involutory reverser.

These are counts for one named reversing permutation at a time, not counts of isomorphism classes. In particular the two leading terms singled out in the asymptotic correction are not a count of the nonsplitting classes.

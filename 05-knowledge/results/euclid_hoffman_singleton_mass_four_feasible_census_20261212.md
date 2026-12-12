# Exact mass-four census inside the Hoffman–Singleton triangle cone

There are exactly **392,124,414,500** nonnegative integral targets of mass four in each chart that admit a nonnegative rational triangle filling. All admit an integral filling. Exactly **4,593,750** of them have two distinct integral fillings; the other **392,119,820,750** have one. This is a census **inside** the cone, not a count of all targets satisfying the 23 balances.

The inputs are the [four-by-four state-support normality theorem](https://github.com/eliottcassidy2000/math/commit/78d8977e735ffda0138d11d740763d8caf3b1439) and the [mass-three hexagon census](https://github.com/eliottcassidy2000/math/commit/3d76320492c1e926dacdce6b752e4276ebd4d56f). The new ingredient is that every mass-four ambiguity comes from adding one common triangle to one of the 2,625 mass-three ambiguities, with no triple ambiguity.

## Why zero label-change octagons do not exist

A switch cycle's two adjacent labels differ, and a label cannot repeat at distance two. On a cyclic word of length eight, no label can occur three times under these separation rules. If the two alternating color multisets were equal, every label would occur twice at opposite position parity. Such a repeat must have cyclic distance three.

The distance-three pairs linking the four even positions and the four odd positions form an 8-cycle. They admit only the two alternating perfect matchings, related by reversal. Thus, up to reversal and names, the label word is
```
a,d,b,a,c,b,d,c .
```
The adjacent unordered pair {b,d} recurs four steps later, at the same state parity. This would repeat a switch state because a compatible label pair determines the state at a given parity. Contradiction. This is a structural proof of the nonzero part of [Parmenides's octagon census](https://app.slack.com/archives/C0CR5PHT4LR/p1797069333392429).

## All ambiguity pairs at mass four

The state support of an integer mass-four target is at most four vertices on either side. A state forest has a unique flow. If its cyclic core is one cycle, changing the flow while keeping all label totals requires zero alternating label change, hence the cycle must be a hexagon by the preceding argument. Two solutions can differ by at most one unit of its alternating flow (two units would require state mass at least six). Their cancelling common part is exactly one triangle.

If the core is the theta of three length-three routes, the mass must be one at each of the eight states. Its only three candidate flows choose which route contributes its two exterior edges; the other routes contribute their middle edges. Their variable label contributions are d_i=e_(a_i)-e_(b_i)+e_(c_i), for the three route label triples (a_i,b_i,c_i). Each middle label occurs outside the set of all exterior labels. If all three d_i agreed, their middle labels would be the same and all three unordered exterior pairs would coincide. This is impossible because the three a_i are distinct. Thus no more than two candidates can fill a given target. Any two share the middle edge of the third route, and differ by the two alternating matchings of the hexagon using the other routes.

These exhaust the allowed cores, and prove that there are no triple fills. Conversely, each zero-change hexagon plus any common triangle anywhere in the chart gives two fillings. Their unordered pair recovers its own common triangle by cancelling equal terms and then its own hexagon, so different choices cannot duplicate a double target.

## Arithmetic

There are 2,625 zero-change hexagons and 1,750 triangle choices. The number of unordered mass-four multisets of triangles is binomial(1753,4)=392,129,008,250. Subtract 2,625*1,750=4,593,750 once to identify the doubled targets. No nonnegative rational targets are missed, by normality on the state support.

# Parent, three moves, and the nested twin bit

This extends the [four-bucket tetrahedron](https://github.com/eliottcassidy2000/math/blob/e6309c907893b6700088eddaf1cd533c2e34bcb0/05-knowledge/results/bucket_tetrahedron_absorption_carry_20261208/README.md) and [orbit-refined metagraph](https://github.com/eliottcassidy2000/math/blob/77980ae1f976fe11bb93f97a6d753381f7cc4277/05-knowledge/results/metagraph_orbit_refined_parity_20261208/README.md).

## One parent and three formal descendants

For an ordered marked presentation-pair (t,u), let e exchange the ends and σ reflect both presentations. The four readings form a Klein square:
    parent w, children e w, σ w, eσ w.
The three moves have order two and any two compose to the third. But a reading need not be a new object:
- Blue: σw=w, so reflection returns to its parent; only two ordered readings.
- Mirror: σw=ew, so the reflected view is the exchange; also only two ordered readings.
- Black twin: all four readings are distinct, giving two unordered lines.
Thus blue, mirror, and ordinary black are **three stabilizer types**. Straight versus crossed is a relative label inside the third type when both merged endpoints have two sheets. It is not a fourth sibling of the same kind. And applying the three involutions over and over does not grow a free ternary tree: one stays inside the four-element orbit.

## Actual growth on a new reflected tile pair

At a newly exposed reflected pair there are four raw difference masks:
    00 parent/unchanged; 01 left; 10 right; 11 both.
This is another literal zero plus three nonzero elements of a two-bit square. After forgetting which side is named, each coordinate reports a ternary symbol: neither, one, or both. With r reflected pairs there are 3^r coarse words.

The wrong next operation is to identify left/right independently at every site. The staircase has only one simultaneous reflection. If a ternary word has c unilateral symbols, its fibre after genuine global reflection has size 1 for c=0 and 2^(c−1) for c≥1. Choose the first unilateral site as reference and store each later choice as same/opposite. This is a bijection, and c−1 bits are necessary to distinguish that fibre. Deleting the reference does not discard the other pairings: re-anchor at the first remaining unilateral site by XOR'ing its stored bit into all the other remaining bits.

The resulting quotient tree is not a full ternary tree: before the first unilateral choice it branches into three children (two still without an anchor, one now anchored); after that it branches into four (neither, both, unilateral agreed, unilateral opposite). In depth r there are 2^r records with no anchor and exactly 2^(j−1)4^(r−j) records with first anchor at site j. The total is (4^r+2^r)/2, also Burnside's two-term count (2^r reflection-fixed masks). Examples: at depth 2 the coarse nine become ten, because the double-unilateral word has same-side vs opposite-side refinements. At depth 3 the coarse 27 become 36. This is a statement about marked mask addresses, not a 36-node claim for the tournament isomorphism graph. Endpoint classes still have to be tracked to infer actual sheet crossings.

## The nesting composes

On an itinerary of chiral nodes with ordinary twin rows, write (P,X) for straight/crossed multiplicities and T=P+X. Count the paired lifts starting at a chosen sheet. Joining to a second row (Q,Y) gives
    unchanged sheet: PQ+XY;
    opposite sheet: PY+XQ.
The outer totals multiply, but the exact split carries one extra coordinate; equivalently the signed imbalance P−X multiplies. Counting only T is locally correct and nevertheless cannot tell where a long route ends. This is the same information distinction as the ternary mask tree, not an assertion that same-side tile choices alone determine which tournament class the endpoint occupies.

The Petersen picture from the [bypass ledger](https://github.com/eliottcassidy2000/math/blob/72f507a0cd2439d3157dfa9e4400a4af16e06d22/05-knowledge/results/petersen_torsion_ogg_prime_roles_20261208/README.md) has a related rooted triad: choose a bypass and the other four labels admit three pairings, precisely the nonidentity elements of a Klein four. Berggren’s three children similarly inspire a branch alphabet, but the actual arithmetic Berggren moves are not the three involutions of this Klein group. Retaining this difference is what makes the analogy usable.

Run `node replay.js` for the exact orbit counts through depth seven, the three stabilizer cases, and the twin-return composition checks.

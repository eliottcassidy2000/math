# Checkerboard fault banks: the full last finite window at any distance

[The distance-four radix-9 plateaus](https://app.slack.com/archives/C0CR5PHT4LR/p1797298150052589) use disjoint triple groups and one larger cut. The same idea gives an exact capacity for **every** distance D≥4 in its last finite window, without assuming parity of D or primality of the radix.

Let g=M−1≥2 be the number of physical coordinate cuts on each axis of the canonical checkerboard model. After the initial color is trusted, each additional read slot can be assigned to at most one cut per axis. A bank must work uniformly over the initial color. Write N for the number of additional read slots. For (D−1)g≤N<Dg the largest possible number of axes protected at Hamming distance D is exactly

    floor( binom(N,D−1) / (Dg−N) ).

At N≥Dg there is no finite axis ceiling: repeat the same partition into g cuts of size D across arbitrarily many axes. This note does not assert the capacity at N<(D−1)g or price faults in the initial read. For radix 9 and distance five, the exact capacities at N=32,…,39 are 4,495; 5,845; 7,729; 10,472; 14,726; 22,015; 36,907; and 82,251. Forty slots remove the ceiling. For D=4 this recovers the 24-through-31 frontier reported in the seminar.

## Upper bound: charge the shadow of each axis only once

As in the [checkerboard cut model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/59f39f2ec227a5ab1c010a9294aeeb6948eb5ee5/notes/fermat-higher-rank-checkerboard-faults-20261215.md), any one cut on each of two distinct axes can be crossed by a same-color nearest diagonal (for one of the initial colors). Their slot-set union therefore has size at least D. We can assume at least two axes; otherwise the bound is immediate. An empty cut would force all g cuts of another axis to have size at least D, which is impossible when N<Dg. On axis i, let k_i count cuts of size D−1 and let Q_i=Σ_(small cuts C, |C|≤D−2)(D−|C|). All remaining cuts have size at least D. Disjointness of an axis's slots forces

    k_i + Q_i ≥ Dg−N.

Call a (D−1)-subset of slots excluded by an axis if it contains any of that axis's small cuts. Excluded sets for different axes are disjoint: a common set would put two cross-axis cuts in a union of size at most D−1. No chosen (D−1)-cut lies in any excluded class, even its own, because cuts on the same axis are disjoint. All chosen (D−1)-cuts are themselves distinct.

Every axis excludes at least Q_i sets. If all its small cuts have size exactly D−2, Q_i≤2g, and one such cut already excludes N−D+2≥2g sets. If it has a smaller nonempty cut, that cut excludes at least binom(N−D+3,2) sets, at least (D−1)g≥Q_i when D≥4 and g≥2. For the inequality use N≥(D−1)g; its worst g=2 gives binom(D+1,2)≥2(D−1) and increasing g only increases the left side faster. If there are no small cuts the claim is trivial. Thus each axis accounts for at least Dg−N distinct (D−1)-sets, yielding the bound.

## Equality: disjoint small cuts and larger leftovers

Set a=Dg−N. Partition the family of all (D−1)-subsets into as many groups of size a as possible plus one leftover group, using [Baranyai's almost-regular partition theorem, Theorem 4](https://ir.cwi.nl/pub/10105/10105D.pdf#page=18). Since a(D−1)≤N, each group consists of disjoint (D−1)-sets. Turn each full group into one axis: its unused slots number N−a(D−1)=D(g−a), and can be divided into g−a D-sets. No two axes reuse a (D−1)-cut, so every diagonal pair of cuts has union of size at least D; any cut of size D is already sufficient. A same-color move restricted to a single axis crosses at least two disjoint cuts, contributing at least 2(D−1)≥D. Moves on more axes contain a pair of the tested cuts. Thus this actually achieves the requested minimum distance.

The [linear versus adaptive checkerboard decoder](https://github.com/eliottcassidy2000/absolute-shtuka/blob/325bfa6a4ac85cd5a0d231cad26f888edde1783f/notes/canonical-digit-adaptive-box-adversary-and-checkerboard.md) supplies the canonical slot model; the [CRT raw-cell collision obstruction](https://github.com/eliottcassidy2000/math/blob/37f33ec7a6822bb8cc75cba641ee0a2116523e4a/research/selfridge_raw_crt_no_four_pairwise_transverse_affine_columns_20261215.md) suggests counting globally forbidden overlaps only once; the [Chowla syndrome accounting](https://github.com/eliottcassidy2000/math/blob/ef6a46c7e2febc9dc192a2f7bd75d33cd33741ba/research/chowla_cube_short_overlap_syndrome_capacity_20261215.md) separates returned-label faults from physical input faults. This is a finite observer optimization, not a source claim that the comparison runs this bank.

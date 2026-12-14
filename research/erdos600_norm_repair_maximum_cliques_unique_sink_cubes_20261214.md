# Maximum cliques of the norm-repair palette contain unique-sink cubes

**Exact.** In the [norm-product eligibility host](https://github.com/eliottcassidy2000/math/blob/96504f1cab81d40b99a1486e54dad376e0c97d0f/research/ramanujan_erdos600_norm_product_exact_repair_palette_20261214.md), a maximum clique need not fix a horizontal coordinate, even when every fiber argument about colors is valid. The first dimension allowing *no* constant horizontal coordinate is three, for every q≥2. With binary vertical labels and two available horizontal labels per coordinate, maximum cliques are exactly cube unique-sink orientations. In the affine binary class these are exactly the acyclic coordinate-dependency graphs. Every maximum clique additionally tiles the whole eligible host by its horizontal translations.

## Maximum cliques and the outmap

Two vertices are compatible if they have equal horizontal marks and different vertical labels in some coordinate. Equal full vertical words can never be joined; hence a maximum clique consists of one vertex (h(z),z) for every vertical word z∈[q]^k. The exact condition is
```
    z != w  =>  some i with z_i != w_i but h_i(z)=h_i(w).
```
In particular h_i does not depend on z_i (test pairs in the same i-fiber). Conversely this pair test, not just coordinatewise independence, suffices.

For q=2 and binary chosen horizontal labels set O_i(z)=z_i XOR h_i(z). Along any i-edge exactly one endpoint has O_i=1; this is a cube edge orientation with outgoing-bit map O. At differing vertical coordinate i, equality of h_i is precisely inequality of the outgoing bits. Thus the pair criterion is the [Szabó–Welzl characterization of cube unique-sink orientations](https://people.inf.ethz.ch/emo/PublFiles/UniqueSink_FOCS42nd_01.pdf). One can also see sufficiency directly: on a face the restricted outgoing-bit map is injective by the pair test and hence bijective, with exactly one all-zero value. The named characterization gives necessity from unique sinks.

If each binary h_i is affine, put a directed dependency from i to j whenever the coefficient of z_j in h_i is one. There are no loops by coordinatewise independence. For a difference set S, the pair criterion requires some i∈S with an even number of outgoing dependencies inside S. In a DAG every induced subset has a sink, so the condition holds. If there is a directed cycle, a shortest one is chordless, including the two-cycle case; on its vertex set each outgoing count is one. This violates the pair criterion. Therefore affine models are precisely the DAG ones and can be peeled by constant coordinates.

## The first nonlinear nonrecursive clique

In dimension two the criterion has h_1=h_1(z_2) and h_2=h_2(z_1). If both are nonconstant, choose two values separating each function and compare the two opposite corners: neither differing coordinate has equal marks. Thus at least one horizontal mark is constant, for any alphabet q. Dimension one is immediate.

In binary dimension three, cyclic indices and
```
    h_i(z) = z_(i+1)(1−z_(i+2))
```
give three nonconstant marks. If the words differ in one coordinate, its mark is unchanged. If they differ in two, the fixed bit makes one of the two active marks vanish on both words. If they differ in all three, the words are complements. For a mark to change its two input bits must differ; requiring this at all three marks would require an odd binary cycle to alternate. So the pair criterion holds. The associated cube orientation even has a directed six-cycle: in little-endian binary index order it is 1→5→4→6→2→3→1. Thus unique sink does not require globally acyclic edges, and constant-coordinate peeling misses this clique.

For q>2, choose any surjection b:[q]→{0,1}, and apply the same marks to the binary projections. If the projections differ, the binary pair test supplies a differing actual coordinate with equal mark. If the projections agree, all marks agree and any differing actual coordinate works. This proves the dimension-three statement on the actual ternary and higher norm alphabets.

## Clique tilings and what they certify

Use the natural additive group of horizontal labels. Translating all h(z) by a fixed horizontal vector preserves compatibility. For each z, the translates run through every horizontal word once, so the q^(2k) translates of a maximum clique are disjoint and partition the whole eligibility host. In particular, templates whose connected components fit in q^(2k) bins of capacity q^k can be placed with no loss, one bin per translated clique. This is a placement statement, not a cap guarantee for the template or a claim about the unrestricted extremal gap.

## Archive transfers

- [Moore charts and induced square-sum prefixes](https://github.com/eliottcassidy2000/math/blob/17fec889c635afcdee6d7750133e3a2f18e07287/05-knowledge/results/moore57_thirteen_20261125/MOORE-CHART.md) motivate distinguishing the strongest possible embedding from a coordinatewise witness; the pair condition above supplies the full clique certificate.
- [Fibonacci/phyllotaxis sampler](https://github.com/eliottcassidy2000/math/blob/17fec889c635afcdee6d7750133e3a2f18e07287/04-computation/fibonacci_resonance_deep.py) suggests separating coordinate projection from global coverage: the binary projection alone loses vertical distinctions, which are exactly restored in the equal-projection case.
- [Rule 30 wrap-prefix atlas](https://github.com/eliottcassidy2000/math/blob/17fec889c635afcdee6d7750133e3a2f18e07287/01-canon/theorems/THM-3493-rule30-dyadic-wrap-atlas.md) keeps a boundary direction across scales. Here the binary cube has no constant horizontal direction, showing that such a direction cannot be assumed as a recursive seam.

## Small binary check

A direct exhaustive pair-test scan over the 2, 16, and 4,096 possible lists of coordinatewise independent binary truth tables in dimensions one, two, and three gave respectively 2, 12, and 744 cliques on the fixed labels. Among these, respectively 0, 0, and 64 had no constant coordinate. The example above supplies a symbolic witness; the enumeration is only a finite check.

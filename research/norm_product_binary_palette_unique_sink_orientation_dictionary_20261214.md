# Two-state norm-product palettes encode unique-sink cube orientations

**Exact dictionary, with a cyclic counterexample to triangular currying.** In the [norm-product box palette](https://github.com/eliottcassidy2000/math/blob/96504f1cab81d40b99a1486e54dad376e0c97d0f/research/ramanujan_erdos600_norm_product_exact_repair_palette_20261214.md), first take two vertical symbols and only two horizontal response states in each coordinate. Fix the color labels by their outputs at the all-reference horizontal tuple. Legal palettes in this anchored, two-state model are in bijection with unique-sink orientations of the cube, not just recursively triangular coordinate updates. The dictionary concerns repair eligibility, not the unrestricted Erdős #600 gap.

## The map and its inverse

Write the color as x∈{0,1}^k. The reference response in coordinate i is x_i. Changing only horizontal response i has to preserve bijectivity with all other responses at reference; hence the alternative response necessarily has the form

    F_i(x)=x_i XOR g_i(x_without_i).

Conversely any such tuple defines an orientation of the k-cube: the i-edge at x points out exactly when F_i(x)=1. Its endpoints give opposite bits on that coordinate, because g_i ignores x_i. This is a bijection between response tables of this form and cube orientations before imposing the transversal condition.

If a set I of responses is switched and the others remain reference responses, the output map fixes the coordinates outside I. So it is a bijection precisely when the outmap restricted to the free coordinates on each I-face is a permutation. This is equivalent to the orientation having a unique sink on every face. One direction is immediate. For the converse fix an I-face and A⊆I: each of its 2^(|I|−|A|) A-faces has one sink, so exactly that many vertices of the I-face have no outgoing edge in A. These counts over all A determine the multiplicities of the full outmap masks by subset inversion; they are exactly the counts of one copy of every mask. This proves the equivalence and gives the inverse, in line with the [usual outmap characterization of unique-sink orientations](https://page.mi.fu-berlin.de/szabo/PDF/uso.pdf).

In particular a direct test on the response tables is: for every x≠y, some coordinate on which x and y differ has g_i(x)=g_i(y). Necessity follows by restricting to the face whose free directions are where they differ; sufficiency gives a separating bit in every mixed response. This is the retained mark. An unlabelled list of the coordinatewise response frequencies loses it.

## Cyclic dependence and failure of sequential composition

For three color bits a,b,c choose
     
    g₀ = (not b) AND (not c),
    g₁ = (not a) AND c,
    g₂ = a AND b.

These three conditions are mutually exclusive. At a pair of opposite cube vertices at most two g-coordinates can differ, so one free coordinate separates. When two input bits differ, the corresponding two g-conditions require opposite values of the bit not changed; they cannot both change. When one input bit differs, its own g ignores it. Thus the pair test always passes. Every response depends on other coordinates, so no coordinate ordering makes this an anchored triangular palette: the first coordinate in such an ordering would have to depend on its own color bit alone.

Now complement g₀ at every color. This preserves the pair test but makes the single-coordinate updates noncommuting. At (a,b,c)=(0,0,1), switching both 0 and 1 in parallel outputs (1,1,1). Applying the 0 update before the 1 update outputs (1,0,1); reversing them outputs (1,1,1). The simultaneous transversal is not a rule for composing the separate reads in arbitrary order. The base box tuple and the labeled switched directions are needed to state the distinction.

For an actual q-symbol box palette with q≥2, reserve two vertical symbols, use these switched rules on the binary color subcube, and leave colors outside it fixed. For each of the three coordinate horizontal labels choose any fixed two-way partition into reference and alternative states. The binary subcube permutes internally for each state choice, and no other color enters it. Keep remaining coordinates fixed. This gives a minimum legal palette for any q and k≥3 (including odd q in the norm-product host), with the same nontriangular witness. More generally, disjoint choices of two-symbol pairs in each coordinate give floor(q/2)^k disjoint color subcubes; independent anchored binary palettes there yield distinct full palettes. No claim that these exhaust all optimal q-symbol palettes is needed.

This dictionary reuses the [carrier, mark, and observer discipline](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/weil-foundations.md). Here the carrier is a cube orientation and the observable is a simultaneous marked box transversal. The noncommuting example is specifically a warning against importing a sequential multiplication law from the rowwise descriptions alone.

# Every dyadic norm quotient pairs the marked positions

[Euler's norm quotient](https://github.com/eliottcassidy2000/absolute-shtuka/blob/87d6c7abb7c52211790e6ebb0b16014702fa45fc/research/euler-project11-double-gate-norm-quotient.md) detects the empty-face bit at the double gate when the clock order is 2 mod 4. There is a uniform model at **every degree cap**: quotienting by the norm folds the positions into opposite pairs, retains complement difference exactly on that folded downset, and kills ordinary boundary. Repeat to fold a whole dyadic subgroup, without changing the input clock by restriction.

## One canonical fold

Fix a marked exclusive block preserved by a cyclic clock H acting by rotations. Let M be its face chain space, with basis the allowed shared masks F. Work over F₂, and let K be the unique order-two subgroup of H when |H| is even. Every H-orbit of faces contributes one orbit-sum basis element to M^H. The full H-norm of a single face is its orbit sum times the size of its stabilizer. That size is even iff the stabilizer contains K. Thus:

    M^H / im N_H  ≅  (span of faces fixed by K)^(H/K).

The canonical map is coordinate projection onto the K-fixed faces, not a choice of representatives. Such a face is a union of pairs of positions swapped by the half-turn (only pairs available in the marked shared block are used). Identifying each pair with a vertex gives an ordinary downset on the folded circle.

Both differentials are H-equivariant, so they preserve the norm image. On a union of pairs, ordinary boundary deletes one position; none of those subfaces is K-fixed, and the quotient differential is zero. Complement difference deletes every nonempty subset. After projection onto K-fixed faces, precisely the deletions of nonempty unions of pairs survive, each with coefficient one. Therefore it becomes the ordinary **complement difference of the folded faces**, not a weighted boundary. Nonfixed H-orbits cannot leak into the result, because they span the norm image and the differentials preserve that image.

This explains Euler's rank-one empty-face quotient at the double gate without relying on the small size of that gate. It also separates two operations from the atlas's gluing framework: restricting the clock makes more named states visible, while taking this quotient keeps the clock but removes exactly its norm-generated records.

## The terminal curve of a dyadic clock

Write |H|=2^v u with u odd, v≥1. Iterate the fold v times, using the residual clock for the next norm quotient. After j steps the quotient is the invariant face space of masks made of full orbits of the order-2^j subgroup of H, with those orbits treated as vertices and residual clock H/H_(2^j). Complement remains complement at every step; the original ordinary boundary stays zero after the first step. The identification follows inductively because the half-turn of the residual rotation pairs the previous blocks into the next blocks. In particular it is determined by the original marked action and cap, not by choices of splittings.

In the pure block on g positions, put b=2^v. If b<g, the first nonempty terminal vertex is an evenly spaced b-position mask with gap g/b. Its strict degree gate (maximum included degree) is

    D_b = 2^(g/b)·(2^g−1)/(2^(g/b)−1).

Indeed the largest rotation has the top bit, with every (g/b)-th position thereafter, and the mask occurs in both exponents. Every single b-block has the same degree. Adding another full block strictly increases the maximum, so at D_b the terminal downset has just empty face and singleton blocks. The residual clock has odd order u and acts freely on those blocks. Hence complement sends every vertex orbit sum to the empty face, and has rank one; boundary inherited from the original comparison still has rank zero. Below D_b there is no nonempty face, so both ranks are zero. This gives an **exact first terminal detection degree** for fixed H. If b=g, the sole full block is forbidden by line-evenness, so the terminal quotient never detects a bit.

Example: in field degree g=12 with the full order-12 clock, first fold to pairs and then to four-position blocks. The terminal complement rank first becomes one at degree 4680. In contrast Euler's index-two restriction chooses an order-six clock and detects the double gate at degree 4160. These are different ways of carrying the same even action: the earlier detection uses a refined mark, while the later one is a canonical quotient tower of the original mark.

Scope: finite marked downsets and hyperbola read comparisons, not a general retraction or integral descent.

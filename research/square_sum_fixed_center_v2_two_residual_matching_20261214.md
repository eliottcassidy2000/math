# A residual affine matching at centers 32u²

If u is positive and coprime to 6, then for C=32u² the fixed-center square-sum subdivided-star height satisfies
```
H_C(r) ≥ (256/207)² r² − O_u(r).
```
In particular it applies to center 32. This is an integer matching bound, not a modular-palette obstruction or sharpness claim. The [switched palette](https://github.com/eliottcassidy2000/math/blob/5884ecc31d170227e4c6c282c266d3cda559ac31/research/square_sum_fixed_centers_parity_switch_and_port_reduction_20261214.md) gives upper coefficient 16/9 for this family.

**First bank.** Write s=4u, so 2C=4s². For roots b=4k−2s use the offset identities from the switched palette. If k is odd use a=3k+s; if k≡2 mod 4 use a=3k−4s. They give bona fide conflicting pairs, with a respectively odd or 2 modulo 4. The partner maps are injective within each family and the two families are disjoint by parity. Their slope in b is 3/4, so all but O_u(1) eligible roots through M can be matched. This makes 3M/16−O_u(1) disjoint conflict edges. The unused sector k≡0 mod 4 consists of roots b≡8 mod 16.

**Second bank entirely in the unused sector.** Write roots as 8A and 8B with A,B odd. The normalized conflict equation becomes A²+B²−Z²=u². Use
```
A = (3k+u)/2,   B = 2k−u,   Z = (5k−u)/2,
```
which is the ordinary offset identity with parameter u, divided by four at the level of squares. Choose one odd class of k mod 4 with 3k+u≡2 mod 4, so both roots are odd. The interval [3M/64+O_u(1), M/16+O_u(1)] works: the largest 8A is 3M/4+O_u(1), while the smallest 8B is 3M/4+O_u(1). Choose the lower endpoint correction sufficiently large that the two root ranges are disjoint. Each range is strictly increasing in k, and there are M/256−O_u(1) terms in the chosen residue class. Every endpoint is 8 mod 16, so none overlaps the first bank.

The combined matching has (3/16+1/256)M−O_u(1)=49M/256−O_u(1) edges. Any independent port set through M loses one root per edge, so r≤207M/256+O_u(1), and M≤sqrt(H_C(r)+C). This proves the stated height bound. The second bank is a genuinely new pair routing, not a second count of the same four-root block.

## Stronger second bank by counting the exact affine forest

The disjoint-size restriction in the first proof is unnecessary. Write T=M/8, and restrict the same normalized identity to the one odd k-class modulo 4 giving A odd. On all but O_u(1) of these parameters with positive B≤T, the identity is a descending edge from odd root B=2k−u to odd root A=(3k+u)/2=(3B+5u)/4, also within the cutoff. There are T/8+O_u(1) such source roots; they occupy a single class B≡b₀ mod 8. Each has one outgoing edge. The map to A is injective, and a destination is itself a source iff A≡b₀ mod 8. As consecutive source roots differ by 8, their destinations differ by 6; among any four source roots the destination is in the source class exactly once (all destinations are odd). Therefore T/32+O_u(1) vertices have both an incoming and an outgoing edge in this graph. Discard a fixed initial interval to ensure strict descent; the graph is a disjoint union of paths.

For a path of ℓ≥1 edges, a matching of size ceil(ℓ/2) loses floor(ℓ/2) relative to the edge count. This loss is at most ℓ−1, the number of internal vertices. Consequently the second bank has a matching of size at least T/8−T/32−O_u(1)=3M/256−O_u(1). Its labels remain entirely 8 mod 16 in the physical root chart. The combined first and second banks force
```
H_C(r) ≥ (256/205)² r² − O_u(r).
```
This refinement only uses path arithmetic: the partner map is injective and one in four residual links can run into another source.

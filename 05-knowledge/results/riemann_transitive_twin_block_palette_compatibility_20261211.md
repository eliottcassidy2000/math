# The exact local palette rule on a transitive tournament twin block

Take a fully pinned transitive block on b vertices. All vertices of the block have identical pinned contacts to outside vertices, so a local relabeling of the block leaves the outside prescription intact. Suppose that within the block each opposing color pair has its own total-order orientation template. Call the templates locally universal if every edge coloring of a transitive b-vertex host can be relabeled to satisfy the template of each edge's own color. Neutral colors impose no orientation; they can be left out of the test since replacing them by a reference color is stronger.

**Classification.** Normalize the first color template to 1<2<...<b. The other templates must all be obtained by reversing subsets of **one common matching of adjacent position pairs**. This condition is both necessary and sufficient. In particular overlapping local flips assigned to different colors cannot always be repaired, even though each color alone would pass.

## Necessity: two very small test colorings

First color just one nonadjacent host edge (i,j), j≥i+2, with color C, and all other edges with the reference color. The only possible inversion of a successful relabeling would involve that one host edge, since every other comparison must obey the reference order. But a nonadjacent rank pair cannot be the sole inversion of a permutation: some intermediate rank must then invert with one endpoint. Thus the relabeling is the identity, so C must agree on this nonadjacent position pair. Testing every C proves that all nonadjacent comparisons coincide. Each other template can therefore reverse only a matching of adjacent pairs (two consecutive inversions would force a nonadjacent one).

Suppose nevertheless that neighboring adjacent pairs (i,i+1) and (i+1,i+2) are reversed by colors C and D respectively, not necessarily the same. Color host edge (i,i+1) with C and host edge (i,i+2) with D; make every other edge reference-colored. Since all templates agree on nonadjacent **positions**, a successful relabeling can only permute the host by a matching of adjacent swaps. That means its inverted **host rank pairs** are also adjacent. The only possible inverted host pair with a non-reference color is (i,i+1). Identity fails there; swapping it is the sole remaining option. This moves the originally long host edge (i,i+2), of color D, onto positions (i+1,i+2), with its original direction unchanged. The D template reverses it, so this option fails too. The independent swap requirement is therefore necessary even across colors.

## Sufficiency and enumeration

Start in the reference order. On any edge of the common matching, swap its endpoints iff its current host color asks for the reversed direction. These permutations commute and preserve the color pair on their own edge. All positions outside the matching keep their reference direction: a product of disjoint adjacent swaps has inversions exactly on its swapped pairs. They also keep all outside pinned contacts because the block vertices have identical pinned contacts for all colors. Hence the repair works for any host coloring.

With r opposing color pairs and the reference order fixed, the number F_b of locally universal ordered template families is the weighted matching polynomial of a b-vertex path at activity 2^(r−1)−1. On each selected pair choose the nonempty subset of non-reference colors that invert it. In particular F₀=F₁=1 and F_b=F_(b−1)+(2^(r−1)−1)F_(b−2). The maximum number of distinct color words in one block is min(r,2^floor(b/2)). A direct exhaustive local check verified the criterion on 648 template families over sizes 2–4 with two or three colors.

This generalizes the [twin-edge sufficient mechanism at seven vertices](https://github.com/eliottcassidy2000/math/commit/857397915ca16c979a933a667631e0b9bc853fd8) within a transitive twin block. Failure of the local criterion does **not** prove failure of a global palette chart: a global relabeling might choose a different embedding of the block or move outside it.

## Archive draws

- [Transitive blocks of a signed twin graph](https://github.com/eliottcassidy2000/math/commit/78adfbf743cc209e9638cd847244d27158a1ae3a): use the inside/outside distinction when transporting the labels.
- [Permutohedra in the transitive tournament metagraph](https://github.com/eliottcassidy2000/math/commit/47f9435010ef44e921bd735bd9066e08deedac49): adjacent swaps are exact coordinates for the only allowed local inversions.
- [Domino matching parity](https://github.com/eliottcassidy2000/math/commit/424b4ab76ef0e1c930a9bad2b5ed04d02580faa0): count simultaneous flips by nonoverlapping edges rather than a product over all local moves.

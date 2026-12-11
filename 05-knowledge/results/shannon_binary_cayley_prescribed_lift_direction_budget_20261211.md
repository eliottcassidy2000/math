# Minimum direction budget with a prescribed lifted endpoint

Nemenyi's [direction budget](lovasz_binary_cayley_exact_hamilton_direction_budget_20261211.md) does not prescribe the endpoint upstairs. In Cay(F₂^r,S), record a path's parity vector z∈F₂^S: z_s=1 iff color s occurs an odd number of times. This is its displacement in the cube cover, with quotient map z↦Σ z_s s. A Hamilton path to d≠0 requires |z| odd and Σ z_s s=d. A Hamilton cycle requires even |z| and Σ z_s s=0. The result below attains the support-rank lower bound for paths of support nullity at most one, and for an arbitrary number of direct-sum even circuits in the parity support.

## The lower bound

Write U=supp(z), k=rank(U), h=|U|−k. Every direction in U must be used, and at least r−k others must be used to span. Hence at least r+h directions are needed. Pick a set D⊆S of r−k elements extending span(U) to the full space, and work only with U∪D. We now construct paths meeting this lower bound in the cases claimed.

## No circuit, or one odd circuit

If U is independent, U∪D is a basis and the cube's usual Hamilton laceability gives the path. Its direction parity is necessarily z, by uniqueness of the basis representation of d.

If h=1 and the sole circuit C of U has odd size, U∪D is a direct sum of the circuit and independent directions. Its graph is an odd folded cube times an ordinary cube and is Hamilton-connected. For completeness, the two lifts of any nonzero folded endpoint difference are complementary, so precisely one is odd; omit any coordinate not in that odd representative and use Hamilton laceability of the resulting basis cube. Hamilton-connectedness is preserved by a Cartesian factor K₂: for endpoints in the same layer take a spanning path there and replace one of its edges by a detour through a spanning path in the other layer, with two vertical edges. For endpoints in different layers take two spanning paths meeting at a shared bridge index distinct from both endpoint indices. Iterating handles the independent directions. The only nonzero relation has odd parity, so exactly one of the two possible representations of d has odd weight. This is the prescribed z.

Hamilton laceability of the ordinary cube follows by splitting on an endpoint-differing coordinate. The endpoint residues have equal parity on the remaining coordinates. Choose a bridge residue of opposite parity and concatenate the two recursively constructed paths.

## Even circuits: a winding cycle, a zero cycle, and a shared edge

Let C be an even circuit of size m, and G_C the folded cube on its span. For any one color e of C, there are Hamilton cycles in G_C, both containing the same specified e-edge, with parities respectively 0 and the full circuit C.

* Zero: take a basis by omitting some other color, and use a Hamilton cycle of that ordinary cube through the edge. A cube of dimension ≥2 has a Hamilton cycle by the reflected Gray ordering, and translations and coordinate permutations make every edge eligible.
* Full: omit e instead. Its endpoints have basis difference consisting of all m−1 colors, an odd number. A spanning cube path between them and the e-edge form a Hamilton cycle. The path uses the other m−1 colors oddly and does not use e.

The product operation now preserves the whole requested lift. Suppose there is a Hamilton path in a positive-rank graph H with parity z_H. In H×G_C, visit the G_C layers in the order of that path. At each layer use a spanning path obtained by removing the shared edge from one of the two cycles; alternate its direction from layer to layer. Consecutive layers connect at the correct endpoint of that edge. There are an even number of layers, so the endpoints have the same C-coordinate. Use the full cycle in one layer and the zero cycle in all others. The removed e-edge cancels in the sum across all layers, so the parity in C is exactly the full circuit. The parity in H is unchanged. The construction also works when the path in H is replaced by a Hamilton cycle of even length; alternation is then consistent at the seam. Translations allow any starting C-coordinate.

In particular, if h=1 and the sole circuit is even, the endpoint projects trivially to its span because all its elements belong to U. In the complementary basis factor the endpoint parity is odd, and its projection is nonzero; start with the laceable cube path there, then apply the product operation. This proves the sharp value r+1 for either parity of a sole circuit.

More generally suppose the matroid on U splits as a direct sum of single even circuits and a remainder U₀ of nullity at most one. Then U₀ has odd size and its endpoint projection is nonzero (the full circuits sum to zero), with one exception to check: if U₀ itself is an odd circuit and there are no independent elements in U₀, the total endpoint would be zero, excluded for paths. Use the nullity ≤1 construction on U₀ plus the independent completion D, then adjoin each separate even circuit. This proves the exact budget r+h at arbitrarily large h in this family.

For cycles with nonempty parity support a direct sum entirely of even circuits, start with a winding cycle in one factor and apply the same product operation for the other circuits. When adding a completion direction K₂ in which the parity must be zero, splice a zero-parity Hamilton cycle in the second layer into an edge of the first at the shared color. Such a second-layer cycle exists through that edge by selecting a basis containing its color. The two deleted edges and the two new edges cancel in the parity sum. The resulting cycle also meets the lower bound r+h. Thus even circuits can carry full winding, unlike the odd folded-cycle obstruction; no conclusion is claimed for arbitrary overlapping circuits.

## Explicit check: an even circuit where winding is required

Take S={1,2,4,7,8} in F₂⁴ (integers written in binary), with parity support S and endpoints 0 and 8. The even circuit is {1,2,4,7}. Using e=7, the paths in the two 8-vertex layers are [0,1,3,2,6,4,5,7] and, before adding 8, [7,6,1,3,4,5,2,0]. The first uses only the other three colors and ends with their total. The second uses 7 and two other basis colors and ends with parity just 7. Check both are Hamilton paths: the second displayed path uses [1,7,2,7,1,7,2], with parity only 7. The shared bridge is 7→15. This 15-edge path uses all five directions and its parity is the entire S. No four-color route can realize that parity.

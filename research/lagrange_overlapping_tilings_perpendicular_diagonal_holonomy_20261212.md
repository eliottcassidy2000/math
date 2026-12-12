# The two diagonals of a tiling square: reflected contraction and holonomy

**Result.** A shared reflexive diagonal gives an exact two-tiling chart of size n+2. Turning it to the perpendicular diagonal gives the same chart after column reversal. In open products this is a change of registration; in a network of products the relative reflections have a cycle invariant. Reflection-equivariant closed traces miss the entire invariant in characteristic two, but one marked port detects it over every field. The two cuts also impose genuinely different binary complement conditions.

## The two sizes and the two cuts

Use ports i=0,…,n−1. The [strict chart](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-5041-matrix-tiling-pair-dictionary.md) takes the two off-diagonal triangles of A, transposing the lower one for storage. The strict cell i<j is stored at chord (i,j+1) of the marked Hamiltonian spine on 0,…,n; each half is an order-(n+1) tiling. For the inclusive chart use i≤j and chord (i,j+2) of the spine on 0,…,n+1. These are exactly all nonspine chords of that spine, and i=j labels its length-two chords. Two order-(n+2) tilings encode a matrix exactly when those n chord bits agree. Thus the overlap has n bits, not two independent n-bit diagonals. These are marked tiling charts, not a bijection between ordinary unmarked tournament classes.

Write bar(i)=n−1−i and R for port reversal. The perpendicular diagonal i+j=n−1 becomes the reflexive diagonal of A R; its inclusive chart overlaps on the n bits A_(i,bar(i)). The two diagonals are disjoint if n is even and intersect in just the center if n is odd. Consequently the two erased-diagonal views jointly determine A except for one central bit at odd n, whereas either view alone omits n bits.

An extra restriction is to demand a genuine complement line off each cut, **keeping the entries on the cuts as overlapping bits**, not forcing them to zero. This requires A_(i,j)+A_(j,i)=1 off the reflexive cut and A_(i,j)+A_(bar(j),bar(i))=1 off the perpendicular cut. The two reflections commute. Off both cuts an orbit has four entries, with alternating complement values and one free bit; on either cut, away from the center, the other reflection pairs its entries and leaves one bit per pair. The common center is unconstrained. Thus the number of compatible matrices is

    n=2r:   2^[r(r+1)];
    n=2r+1: 2^[(r+1)^2].

In particular the two complement relations on the 4×4 square leave exactly 64 choices. This is not an identification of those boards with ordinary unmarked classes. Forcing both diagonals to zero instead is inconsistent for n≥2, because the main-chart complement rule applies to the reflected pairs on the other diagonal.

## Multiplication as a registered path contraction

Matrix multiplication sums over two-step paths with the two middle copies identified. If the seam identifies i with bar(i), the contraction is A R B instead of AB. This is the same shared-index mechanism used by the [OpenAI matrix-multiplication tensor](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/intro.tex), but here one records an exact port bijection, not a tensor price. The reflected product A⋆B=A R B is associative, with identity R, and A↦A R identifies it with ordinary multiplication. That coordinate change is available when the outer frame can move with it; it does not assert AB=A R B when the frame is fixed.

For a closed product M the ordinary diagonal sums to tr(M), weighting returns to the same port. The perpendicular diagonal sums to tr(MR), weighting returns to the reflected port. For a general graph of frames put a bit s_e on each identification edge, representing R^(s_e). Reversing one whole local port frame adds 1 to the bits of its incident edges; all attached matrices must transform in that frame as well. This is [signed-graph switching](https://doi.org/10.1016/0166-218X(82)90033-6). Switching can make all edges of a spanning forest ordinary, and the remaining bits are exactly the reflection parities on the fundamental cycles. Thus the space of pure registration classes is H¹(graph; F₂), of dimension b₁. This classifies the reflection registrations, not arbitrary matrix tensors modulo all basis changes.

There is a literal covering graph: for a two-port reflection orbit {i,bar(i)}, lift each graph vertex to two copies and cross the sheets precisely along reflected seams. Over a connected base the lift is connected iff some cycle has odd reflection parity. If n is odd the middle port gives one additional unbranched copy of the base, since it is fixed by both seams. On a chain every seam can be absorbed into a choice of frames; when the chain closes an odd parity exchanges the two port sheets.

## A sharp two-adic blind spot, and the mark that repairs it

Suppose all weights on a closed product commute with R, so the holonomy can be collected at one location. Then the two possible reads are tr(M) and tr(MR), with M commuting with R. Over the integers their difference is

    tr(M)−tr(MR) = 2 tr(M restricted to the antisymmetric subspace).

The trace on the right is an integer: the subspace has the integral basis e_i−e_bar(i), choosing one i per pair, and any integer M commuting with R preserves that lattice. The bound is sharp: take M to be the binary projection that is identity on one reflected pair and zero on all other ports. Its two traces are 2 and 0. The same divisibility holds mod 2^k, since an equivariant matrix mod 2^k lifts to an integer equivariant matrix by choosing a common representative for each reflected orbit of entries. In characteristic two there is also an intrinsic proof: R=I+N with N²=0, so MN is square-zero and tr(MN)=0. Thus **no** such reflection-equivariant scalar trace can recover any cycle parity in characteristic two; mod 4 is the first dyadic precision where a test can recover it.

One *non-equivariant* binary pin E_ii with i≠bar(i) gives tr(E_ii)=1 and tr(E_ii R)=0, so the marked test detects reflection in every characteristic. Applying it around each fundamental cycle yields exactly b₁ independent bits; fewer than b₁ binary tests cannot distinguish 2^b₁ pure registration classes. Without the pin, an unmarked trace loses a genuinely integral bit even though the full transport matrices I and R remain distinct. Direct exhaustive checks on all 2⁴, 2⁹, and 2¹⁶ binary squares confirmed the simultaneous-complement counts for n=2,3,4 and even trace differences for every R-equivariant square there.

The finite dictionary is: strict halves encode free arcs; a shared diagonal supplies a boundary agreement; a perpendicular seam changes the registration; closed registrations carry a graph cohomology class; a trace can forget that class at a specific prime. This does not supply an absolute shtuka. The next precise cross-place question is which Frobenius-compatible return observables carry the marked parity bit on overlaps rather than only their scalar traces.

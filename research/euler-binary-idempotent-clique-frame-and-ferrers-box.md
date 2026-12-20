# Two extremal clique geometries in the marked idempotent model

Work with the [binary nonincident flag model](./paley-octad-rank-one-idempotent-matrix-gluing-all-dimensions.md), where P=vα and α(v)=1, on a fixed sheet. The point and functional are both nonzero and uniquely identified over F₂.

## No cross nonincidences: a basis frame

If each distinct pair of flags (v_i,α_i),(v_j,α_j) is disjoint with zero crosses, then α_i(v_j)=δ_ij. The v_i are independent and the α_i are their duals on their span. The maximum size is n; every smaller clique extends to size n by choosing a basis of the common kernel of the α_i and extending the dual basis. Thus all maximal cliques are unordered bases with their dual basis attached. Their number is |GL_n(F₂)|/n!.

## Both cross nonincidences: affine boxes

Use pairwise disjoint flags with both cross evaluations equal to one. Choose one point v₀, and put L=span{v−v₀ : v seen in the clique}. Every functional in the clique vanishes on L and takes value one on v₀. Consequently v₀ is not in L, and the point pool lies in the affine space U=v₀+L of size 2^d, while the functional pool lies in the affine space of functionals equal to one on U, of size 2^(n−d−1). Disjointness means each side uses distinct entries, so a clique is precisely a partial matching inside such a compatible box, taken with the actual point span when an intrinsic mark is needed.

The maximum size is **2^floor((n−1)/2)**. The upper bound follows by balancing the two exponents; it is attained by taking an affine U of balanced dimension and matching distinct points and functionals up to the smaller capacity. More strongly, in any fixed box, every partial matching can be extended to cover its smaller shore. When n is odd, a maximum clique necessarily exhausts both shores of its intrinsic balanced box, hence is a bijection of equal-sized affine spaces. When n is even, its intrinsic point-box dimension may be n/2−1 or n/2; at least one shore is exhausted. This is a literal two-readout packing law in the algebraic model, distinct from the ordinary rank-one 'shared endpoint' cliques.

At n=4, zero-cross cliques have maximum four and two-cross cliques maximum two. At n=5 the two-cross maximum doubles to four, while the zero-cross maximum becomes five. Thus the two matrix-power conditions grow differently even though rank alone labels both as rank two. Only n=4 is identified here with actual oriented Paley octad switching classes.

# A half-integral Pythagorean cut law for the Moore exterior

Conditional throughout: take a degree-57 diameter-two Moore graph with two mutually anticomplete induced Hoffman–Singleton subgraphs (H,K). The [two-cover construction](riemann-moore-rectangle-two-covers-permutation-register.md) gives a 50×50 rectangle R and 650 exterior vertices U. Let D be adjacency on U, and N the U-by-R incidence matrix. Each row of N is a permutation matrix on the rectangle when reshaped; each cell has 13 neighbors in U. We use the original [Hoffman–Singleton adjacency method](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) and the previously derived identity NNᵀ=56I+J−D−D², with D 7-regular.

## The exact triple

On the sum-zero subspace, put L=7I−D, B=2D+I=15I−2L and C=2Nᵀ. Then

    BᵀB + CᵀC = 225 I.
    ||(D+I/2)f||² + ||Nᵀf||² = (15/2)² ||f||².

This has a literal distinguished odd leg B≡I mod 2 and an even leg C≡0 mod 2 on the centered integer lattice; division by two exposes the genuine half-unit center rather than making parity disappear. The Euclidean parameter factors are L and 15I−L: on the centered subspace N Nᵀ=L(15I−L). This is the operator version of using a difference and product of opposite-parity parameters, not a claim that every vector yields three integer lengths. The useful actual observable is the leg norm on centered cut indicators.

Archive draws:
- [Half-speed diagonal grid](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/half-speed-diagonal-grids-figurate-defects-and-gilbreath.md): keep the half-unit offset and the parity mark, rather than just the product.
- [Square-sum Pythagorean tangents](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/square-sum-pythagorean-tangent-pell-orbits.md): preserve the named physical edge before taking the quadratic invariant. Here those marks are the permutation cells and cut incidences.
- [Parity carriers and odd girth](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/parity-carriers-odd-girth-and-the-square-sum-tetrahedron.md): the parity shadow is weaker than the geometry. The combined identity below retains actual integer occupancies, not just parity.
- [Balanced half-fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/moore57-balanced-half-fibers-exclude-both-29-profiles.md) uses root leaf-branch matchings; the present half-bisection concerns the different 650-vertex exterior, so its cut number is not comparable to the 30 mixed matchings there.

## Exact tariff for every exterior cut

Let S⊂U have size s=50a+j, 0≤j<50; write b for its cut size in D and d_v for the number of cut edges at v. For each rectangle cell w, put q_w=|N(w)∩S|−a. Each rectangle row and column sums to j in q, by the permutation property. Center f=1_S−(s/650)1; then Nᵀf=q−j/50. The Laplacian identities are fᵀLf=b and ||Lf||²=Σ_v d_v². Taking the even-leg square gives

    Σ_w(q_w − j/50)² = 15b − Σ_v d_v².

Now Σq_w=50j and Σd_v=2b, so rearranging yields the exact integer law

    13b = j(50−j) + 2 Σ_w binom(q_w,2) + 2 Σ_v binom(d_v,2).

The binomial q(q−1)/2 is nonnegative for every integer, including negative q. Each surcharge counts explicitly: deviations from floor-or-ceiling cell occupancy on one leg, repeated use of a vertex on the other. Both vanish precisely when the cell offsets are a 0/1 board (necessarily j-regular along both axes) and the cut is a matching. The centered half-integral register alone does not imply such simultaneous equality.

Consequences:
- b≥ceil(j(50−j)/13), and b≡s≡j mod 2 since D is 7-regular. For b≤4 the shore size must be divisible by 50; for b=5 or b=7 the only possible size residues are ±1, and b=6 again forces residue 0.
- A 325|325 bisection has j=25. It needs at least 49 edges. If b=49 the two surcharge sums total exactly six. In particular at most six rectangle cells can have occupancy other than 6 or 7, and at most six exterior vertices can touch more than one cut edge, with those exception counts sharing the same budget. If b=51 the total rises to 19.
- Simultaneous zero surcharge at nonzero j requires j≡0 or 11 (mod 13), i.e. j in {11,13,24,26,37,39}. This is necessary only. Attainability of 49 and the existence of the ambient graph or the two subgraphs are not claimed.

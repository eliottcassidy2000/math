# The fifteen-axis net gives a reversible Moore assembly test

Assume the maximally disconnected case of the [far-equality Latin resolution](https://github.com/eliottcassidy2000/math/blob/0fdb05857b611fb5c00d0e3bf0ac176578801378/research/lagrange-moore-far-equality-rectangle-latin-resolutions.md): the 650 residual vertices split into thirteen components of size 50. The original two shores plus these components give fifteen mutually anticomplete Hoffman–Singleton graphs. I extend [Littlewood's two-cover transfer](https://github.com/eliottcassidy2000/math/blob/945e9d6d09836f185cbdf8655a1c85e263ea492f/research/littlewood-moore-rectangle-two-covers-spectral-transfer.md) to an exact reversible assembly in this extreme case, and give a small-characteristic necessary test.

## Exact assembly

Take a 2500-row orthogonal array with 15 columns of alphabet size 50 and strength two, index one (equivalently the two Cartesian axes plus 13 mutually orthogonal Latin squares). Put a Hoffman–Singleton graph with adjacency A_i on the symbols of each column. Let N_i be the 2500×50 indicator incidence matrix for column i, and let D be a simple undirected rectangle graph on the 2500 rows. Attach each row vertex to its single named symbol in each of the fifteen separate symbol graphs.

This is a degree-57 Moore graph **if and only if** both conditions hold:
1. For every column, D is a 50-sheet cover of its Hoffman–Singleton complement: D N_i = N_i(J−I−A_i).
2. On the orthogonal complement of all column-symbol indicators, D has only eigenvalues 7 and −8.

Necessity of the covers is the unique-common-neighbor check on a row vertex and a symbol. The degree is then 42+15=57 at a row and 50+7=57 at a symbol. Distinct-column incidence matrices satisfy N_iᵀN_j=J, and N_iᵀN_i=50I. The diagonal symbol block of the global identity A²+A=56I+J follows from A_i²+A_i=6I+J and the 50 contacts per symbol. Its off-diagonal symbol blocks follow from the orthogonal array. Mixed row-symbol blocks follow from the covering identities, since D N_i+N_i A_i+N_i=J.

The remaining row block is
```
D²+D = 56I+J−sum_i N_i N_iᵀ.
```
On constants the equation is 42²+42=56+2500−750. The fifteen centered column spaces of dimension 49 are mutually orthogonal. On each, D acts as −I−A_i, giving eigenvalues −3 and 2, both satisfying λ²+λ=6=56−50. On the complement of those spaces and constants the displayed equation is precisely condition 2. This proves the iff. The two conditions are meaningful for candidate arrays without assuming an ambient Moore graph.

The residual test space has dimension 1764. The zeros on the diagonal of D (trace 0) give exactly 980 eigenvalues 7 and 784 eigenvalues −8 there, since the inherited part of the spectrum is 42 once, −3 with multiplicity 420 and 2 with multiplicity 315. This matches the two-cover calculation when all thirteen components have size 50.

## A characteristic-five filter

Reduction of the row-block identity gives, with M=D−2I over F₅,
```
M² = J − sum_i N_i N_iᵀ,    M⁴=0.
```
Indeed J²=0, both mixed products with J vanish since each indicator matrix has column sum 50, and the square of the sum of the Gram matrices is 15·14·J=0: every cross-column pair contributes J, whereas the diagonal terms vanish. This supplies a sparse exact filter before any numerical eigensolve. It is only necessary, not sufficient by itself.

No existence claim is made for the orthogonal array with a compatible D, for the 13-component extreme, or for the Moore graph.

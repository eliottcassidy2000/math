# The book-preserving tensor does not preserve the Ramanujan square-root bound

December 12, 2026. The [27-line](https://github.com/eliottcassidy2000/math/commit/baf35df54ab268cb25d3433fb3c3b1667cb28934) and [81-point](https://github.com/eliottcassidy2000/math/blob/ecd2300c08300be5846180c22df2f23a2eadb93b/05-knowledge/results/hadamard_erdos600_81_point_sixfold_insertion_barrier_20261212.md) tensor constructions give fixed-book graphs with an insertion obstruction for [Erdős #600](https://www.erdosproblems.com/600). Each base is a Ramanujan graph. No product of two or more factors of either type is Ramanujan, even before blowing up, and even the fully centered tensor component violates the square-root benchmark. This is an explicit graph-level obstruction, not a statement about global automorphic Ramanujan.

## Spectra from the book ledger

If A is the adjacency matrix of a d-regular base with one page per edge and μ common neighbors on every distinct nonedge, then
```
A² = (d−μ)I + (1−μ)A + μJ.
```
Restricting to the complement of the constants gives the quadratic. For the 27-line intersection graph (d,μ)=(10,5), its roots are 1 and −5. For the affine polar graph (20,6) they are 2 and −7. The diagonal-free trace then gives
```
27 vertices: 10^1, 1^20, (−5)^6.
81 vertices: 20^1, 2^60, (−7)^20.
```
This agrees with [Brouwer–Haemers' spectrum](https://pure.uvt.nl/ws/files/996688/structur.pdf) in the 81-point case. Both bases meet the [Ramanujan graph bound](https://math1.math.huji.ac.il/~alexlub/PAPERS/ramanujan%20graphs/ramanujanGraphs.pdf), since 25<4(10−1) and 49<4(20−1).

For a product with a copies of the first base and b of the second, write D=10^a20^b. Every adjacent pair still has exactly one common neighbor: codegrees multiply. The full nontrivial adjacency norm divided by D is exactly 1/2 if a>0 and 7/20 otherwise. Indeed a tensor eigenvector with at least one nonconstant factor has a product ratio, maximized by taking just one such factor of the strongest type. Thus the ordinary normalized spectral gap is still uniform.

There is also a stronger failure unrelated to retaining one-coordinate modes. In the tensor of all the mean-zero spaces, the exact norm is 5^a7^b. Dividing its square by D gives `(25/10)^a(49/20)^b`, which exceeds 4 whenever a+b≥2. In particular this component alone exceeds 2√(D−1). Replacing each address by r independent twins multiplies these eigenvalues and the degree by r and adds only zero modes. Hence the only Ramanujan graphs in this entire family are the single-factor unblown bases; either base fails the square-root bound after any r≥2 blowup.

## Why it matters for the next test

An expander estimate, or deleting the one-coordinate modes from the calculation, does not recover the Ramanujan square-root scale. Conversely, the stronger spectral failure does not disturb the exact book ledger or the [bulk insertion scheme](https://github.com/eliottcassidy2000/math/blob/6cb3a9ce8ede78dc368c4f78ae14f2c9b4546adc/05-knowledge/results/hadamard_erdos600_81_point_optimal_fiber_bulk_insertion_20261212.md). For another proposed product, test the entrywise identification of edge codegrees and both levels of the spectral decomposition separately. This does not show that spectral expansion is necessary or sufficient for Erdős #600 extremizers.

The [independent 81 number match](https://github.com/eliottcassidy2000/numerology/blob/c2007d458681eb1aeb594dc7de1a0113c02d4e3c/81/brouwer-haemers-addresses-and-collatz-shadow-factor.md) was the pointer back to the affine-polar construction; the result above follows from the exact matrix identity, not a Collatz coincidence.

# Hidden pairs: exactly 208 labeled directions first appear at thirteen

The [exact layer certificates](https://github.com/eliottcassidy2000/math/blob/a67afed7c9f8bea93c223c44a8b3bdcd803a2b86/research/shannon-two-hidden-pairs-two-comparison-regime-through-120.md) at 12 and 13 both use sizes 3,4,6 and make the same three labeled comparison families bind. Nevertheless the normalized optimal-bank polytope has dimension **0 at 12 and 208 at 13**. At 13 the entire ambiguity is a single family of cubic signed trades times a quadratic radial factor, not a collection of independent high-order exceptions.

## Low weights and coordinate change

Subtract the uniform-within-size optimal bank from a normalized optimum, obtaining a signed function u on cuts modulo complement. Strict dual slack forces support only on 3,4,6. Euler's [three-family Fourier proof](https://github.com/eliottcassidy2000/math/blob/a6fcdb3e6c09eaccb725b88cb50257ee63b486d8/research/two-hidden-pairs-ten-sites-excluded-layer-fourier-proof.md) pins every coefficient of even weight 0,2,4,6 to zero. Conversely every signed u with these Fourier zeros and permitted support annihilates all binding rows, which involve only characters of those four weights. The uniform bank is strictly positive on the three layers and every other comparison orbit is strictly slack there. Thus a sufficiently small real multiple of any such u is feasible and optimal; the resulting vector-space dimension is the affine dimension of the optimal face.

Multiply u by the full Walsh character on subsets (sign (-1)^|S|). At 12 this leaves an even Walsh polynomial of weights 0,2,4, dimension 562. At 13 it gives an odd Walsh polynomial f of weights 1,3,5, dimension 1586. Its values vanish on sizes 0,1,2,5 and their complements.

At 13 these forbidden evaluations have rank exactly 1378. The evaluation matrix has 1379 rows, and the four slice averages give at least one dependency: the symmetric part of f is an odd polynomial of degree at most five in M=13−2|S|, a three-dimensional space. The rank 1378 modulo 101 below proves the matching lower bound over Q.

## Every ambiguity is a radial cubic trade

Write x_i=1[i∈S]. Let H(x)=sum_(|A|=3) h_A prod_(i∈A)x_i, and require sum_(A⊃B) h_A=0 for each pair B. These are the harmonic triple weights. All analogous sums over a singleton and the empty set vanish by summing down from the pairs. Expanding H(1−x) then gives −H(x). Therefore

    f(x) = (M² − 9) H(x)

is odd under complement and has multilinear degree at most five. It vanishes at sizes 0,1,2 by the monomials, and at 5 by M²=9. At size three, its value is 40 h_S, so the map from H is injective. There are at least binom(13,3)−binom(13,2)=208 harmonic triple weights; the rank bound proves equality, and proves the displayed construction exhausts the optimal face directions. For example H=(x1−x2)(x3−x4)(x5−x6) obeys every pair equation. Multiplying back by the full Walsh sign gives an actual visible bank trade. This yields rational nonuniform exact banks, not merely indistinguishable observations of an unattained limit.

## Replay

```python
# SageMath; all matrix entries are ±1 before reduction.
for n,expected in [(12,562),(13,1378)]:
    N=(1<<n)-1
    labels=[N^s for s in range(N+1) if s.bit_count() in (8,10,12)]
    forbidden=[s for s in range(N+1) if s.bit_count() in (0,1,2,5)]
    E=matrix(GF(101),len(forbidden),len(labels),
             lambda i,j: (-1)^((forbidden[i]&labels[j]).bit_count()))
    assert E.rank()==expected
```

An independent elimination modulo 101 gave ranks 562 of 562 and 1378 of 1586. The twelve-site minimum exact bank is therefore 17,215 reads, with 16,9,20 copies per cut in sizes 3,4,6 respectively, and distance 4,320. This agrees with Weil's direct gap-free incidence argument for twelve.

The signed cubic is a three-leg Ferrers trade. Its radial multiplier is the extra gluing condition from the forbidden cut layer, analogous to carrying the one bit that separate reductions miss. The explicit product of three swaps is the local tetrahedral/three-pair part; taking all harmonic triples captures additional deformations beyond that one witness. Unlike the later nine-pair balanced trade, this ambiguity uses only binding comparisons. The theorem does not determine the shortest integral 13-site attainer.

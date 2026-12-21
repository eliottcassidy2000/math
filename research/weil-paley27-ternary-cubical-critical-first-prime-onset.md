# The Paley sheet delays the first critical prime from three axes to five

Let X_d be the directed ternary cubical torus Cay(F₃^d;e₁,…,e_d) and Y_d its diagonal quotient by F₃(1,…,1). Use the directed reduced Laplacian critical group. The [Paley(27) minority graph](https://github.com/eliottcassidy2000/math/blob/9f3a720df2c3ba117b374ecae3e3f6c551e22b5d/research/hardy-paley27-minority-cubical-torus-and-liftable-symmetries.md) is X₃, and its nine-address base is Y₃. In [Cauchy's census](https://github.com/eliottcassidy2000/math/blob/dce1c03e37676072099a6fd5e96e803795a0525a/research/cauchy-paley27-minority-cube-critical-group.md), 7 appears in X₃ but not Y₃. The exact first dimension where it appears in the diagonal quotient family is **five**. The first appearance of every prime ℓ≠3 is as follows.

| Prime | First in X_d | First in Y_d |
|---|---:|---:|
| ℓ≡2 mod 3 | ℓ | 2ℓ |
| ℓ≡1 mod 3, ℓ=x²+xy+y² with x>y>0 | x+y | 2x+y |

This is a statement about the combinatorial family; only the d=3 object here is being identified with the Paley minority graph. In particular it is not a claim about all tournament critical groups.

## Fourier supports and first dimension

Work away from 3. Fourier diagonalization over the unramified coefficient ring obtained by adjoining ω (or in Z_ℓ itself if ω is present) is invertible: the character-table inverse has denominator a power of 3. A character with b entries equal to 1, c entries equal to 2, and d−b−c entries equal to zero has eigenvalue
```
λ = b(1−ω)+c(1−ω²) = (1−ω)(b−cω²)
N(λ)=3(b²+bc+c²).
```
For Y_d only characters with b+2c≡0 mod 3 are retained, equivalently b≡c mod 3. The trivial eigenvalue is the sole free direction. Since the digraphs are balanced and strongly connected, the torsion of the full Laplacian is the reduced critical group: the row and column sum operations split off a zero next to the reduced matrix. Thus to detect a prime ℓ it suffices to minimize b+c over nonzero admissible pairs with ℓ dividing the displayed norm. The multiplicity of each pair is the multinomial d!/(b!c!(d−b−c)!). The formula also determines local Smith valuations away from 3 by taking valuations of each Fourier eigenvalue in an unramified coefficient ring.

If ℓ≡2 mod 3, reduction of the Eisenstein ring is a field modulo ℓ. Divisibility of the norm requires b,c both divisible by ℓ. The cheapest nonzero pairs are (ℓ,0),(0,ℓ), while in the diagonal quotient the cheapest pair is (ℓ,ℓ). At these dimensions every nonunit Fourier eigenvalue at ℓ has valuation one, giving C_ℓ² upstairs and C_ℓ^(binom(2ℓ,ℓ)) at first appearance downstairs.

If ℓ≡1 mod 3, use the Eisenstein lattice and its sixfold units. Each prime over ℓ has a generator of norm ℓ, uniquely rotated into the open sixty-degree sector b,c>0; conjugation swaps the two coordinates in the chosen sector. A nonunit multiplier has norm at least 3 (norm 2 is impossible mod 3), so any other pair in the same ideal has norm at least 3ℓ. Its b+c is at least sqrt(3ℓ), whereas the generator pair has b+c≤2sqrt(ℓ)/sqrt(3). Thus the minimum dimension is x+y, with just the two swapped pairs.

In the diagonal quotient b≡c mod 3 means that the Eisenstein element also lies in the ramified norm-three prime. The minimizing generator now has norm 3ℓ, by the same gap argument. Multiply the norm-ℓ representative by the norm-three generator; up to conjugation and a sixty-degree rotation the pair becomes (x−y,x+2y), with sum 2x+y. The two swapped character types are distinct. Their norms have exactly one ℓ-factor, so for a fixed ℓ-adic embedding exactly one of the two swapped types contributes positive valuation. Thus the first ℓ-primary group ranks are binom(x+y,x) in X and binom(2x+y,x−y) in Y, and their exponent is ℓ.

## Checks and the literal 3→5 transition

| ℓ | First d in X | First d in Y |
|---:|---:|---:|
| 2 | 2 | 4 |
| 7 | 3 | 5 |
| 13 | 4 | 7 |
| 19 | 5 | 8 |
| 31 | 6 | 11 |
| 37 | 7 | 11 |

These were independently checked by enumerating b,c. At ℓ=7, x=2,y=1, the first 7-primary ranks are 3 upstairs and 5 downstairs. In the extremal pairs the two coordinates change from (2,1) to (1,4): retaining the diagonal condition adds precisely the norm-three Eisenstein factor. This is a precise 3→5 transition, separate from classification of [automorphism lifting](https://github.com/eliottcassidy2000/math/blob/fca77cb9f19a5bc8c68f3d4b53aab7d280940185/research/riemann-cubical-diagonal-torus-unique-paley-symmetry-surplus.md) or the [signed return walk law](https://github.com/eliottcassidy2000/math/blob/b707fdea8b76fdc7e29a4d6e360b29353f96711b/research/riemann-paley27-three-state-signed-matching-transfer.md) on the same cover.

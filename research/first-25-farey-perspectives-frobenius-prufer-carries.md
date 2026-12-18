# The first 25: rational-circle perspectives, Frobenius reads, and rooted-tree carries

The [attached rational-circle picture](https://app.slack.com/archives/C0CR5PHT4LR/p1797621275253039) supplies a rational boundary and marked chords. The exact test below uses a rational chord's primitive endpoint columns; it does not assume that every printed bubble in the picture represents a determinant. This extends [the first-42 atlas](https://github.com/eliottcassidy2000/numerology/blob/main/first-42/README.md) and the [root-perspective and carry cards](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md).

## The four perspectives on a rational chord

Write the endpoints as primitive columns u,v in Z², with signs chosen so det(u,v)=n>0. Complete u to an oriented unimodular basis (u,w). There is then an integer k with v=k u+n w, and gcd(k,n)=1 by primitivity. Replacing w by w+j u changes k by a multiple of n. Conversely every unit k gives the normal form (u,v)=((1,0),(k,n)), and a unimodular shear identifies any two forms with the same k mod n. Thus the ordered pairs at determinant n, modulo PSL₂(Z), are **exactly** the units mod n. The determinant-one row is the ordinary Farey adjacency case.

Keep the orientation of the ambient lattice when swapping endpoints: use (v,−u) to maintain determinant n. Its new unit is −k^−1, as −u≡k'v mod n. An ambient reflection negates k; composing the two actions gives k^−1. These give four named viewpoints. Swapping has fixed set k²=−1; the composed view has fixed set k²=1. Just as in the tournament atlas, 'count the views' and 'count the orbits' are different questions. They are not literal tournament conjugacies.

If r_±=#solutions of k²=±1, the count after swapping alone is (φ+r_−)/2; after swapping and reflection it is (φ+r_++r_−+f)/4, where f=1 for n=1,2 and zero otherwise. This is Burnside's lemma applied to the named involutions, even when the action has a kernel. In the first 25, the nontrivial swap-fixed rows beyond 2 are 5, 10, 13, 17 and 25. At 25 the two fixed classes are 7 and 18; at 24 no class is swap-fixed, although all eight classes are fixed by the composed view k↦k^−1.

## The same mark as an integral operator

On R=Z[X]/(X^K,(1+X)^n−1), the unit k gives the automorphism ψ_k(X)=(1+X)^k−1. One can use any positive representative. Since each such image is divisible by X and the group element 1+X is a unit of order dividing n, the map is well-defined, composes by multiplying exponents and has inverse ψ_(k^−1). The four chord views transport exactly to these same operations on the exponent label.

If p^a exactly divides n, reducing at p gives F_p[X]/X^min(K,p^a). The difference of two operator images is a unit times (1+X)^(k−l)−1; its first nonzero degree in characteristic p is p^v_p(k−l). Hence the local read distinguishes k and l iff that degree is below min(K,p^a). The least K that distinguishes the whole unit group by these joint residue reads is max(p^(a−1)+1), omitting the trivial component p^a=2, with K=1 for an empty maximum. For a≥2, k=1 and l=1+p^(a−1) are sharp shared lower probes; for odd p with a=1 take 1 and 2. CRT holds all other components fixed. In particular **24 needs K=5, 25 needs K=6**. This is a literal 24→25 change of observation cost, not the separate analytic dilation 25/24. The [complete Smith law](./absolute-shtuka-frobenius-overlap-all-truncations.md) is finer than this residue-only distinction.

## Why rooted trees count the right states but miss addition

At K=n split off constants. The remaining overlap is Z[X]/(X^(n−1),G_n), with G_n=((1+X)^n−1)/X. Multiplication by G_n is triangular with diagonal n. More concretely, reduce coefficients from low degree up, using X^jG_n to leave each of the n−1 digits in {0,…,n−1}. This is a unique marked digit string: at the first degree of a nonzero difference representing zero the coefficient would have to be a nonzero multiple of n. Use one digit for the root and the other n−2 as Prüfer symbols. This gives a direct marked set bijection to rooted labelled n-vertex trees, of size n^(n−1), with the one-vertex convention separately.

Compare addition with the complete graph's degree-zero lattice Λ={z∈Z^n: sum z_i=0}. Its Laplacian nI−J restricts to nI, so Λ/nΛ has exponent n and the same state count. If n is prime the overlap also has componentwise digit addition: all intermediate binomial coefficients of G_n are divisible by n, and the leading X^(n−1) term is truncated. If n is composite and p its least prime factor, n=−sum_(j≥1) binomial(n,j+1)X^j in the overlap. Below j=p−1 every relevant coefficient is divisible by n, because j+1 is coprime to n. At j=p−1 the coefficient has p-adic valuation v_p(n)−1, since binomial(n−1,p−1) is a p-unit. So the first nonzero digit of the carry is *exactly* degree p−1. In particular n does not annihilate the overlap and the two groups are not isomorphic. Equal rooted-tree counts, an explicit bijection, and equal addition are three different tests.

## Exact first-25 table

The carry column is the first degree where n·1 leaves a nontrivial digit in the torsion overlap; a dash means none.

| determinant n | ordered φ | invert fixed | swap fixed | swap orbits | four-view orbits | first separating K | first carry degree |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | 1 | 1 | 1 | — |
| 2 | 1 | 1 | 1 | 1 | 1 | 1 | — |
| 3 | 2 | 2 | 0 | 1 | 1 | 2 | — |
| 4 | 2 | 2 | 0 | 1 | 1 | 3 | 1 |
| 5 | 4 | 2 | 2 | 3 | 2 | 2 | — |
| 6 | 2 | 2 | 0 | 1 | 1 | 2 | 1 |
| 7 | 6 | 2 | 0 | 3 | 2 | 2 | — |
| 8 | 4 | 4 | 0 | 2 | 2 | 5 | 1 |
| 9 | 6 | 2 | 0 | 3 | 2 | 4 | 2 |
| 10 | 4 | 2 | 2 | 3 | 2 | 2 | 1 |
| 11 | 10 | 2 | 0 | 5 | 3 | 2 | — |
| 12 | 4 | 4 | 0 | 2 | 2 | 3 | 1 |
| 13 | 12 | 2 | 2 | 7 | 4 | 2 | — |
| 14 | 6 | 2 | 0 | 3 | 2 | 2 | 1 |
| 15 | 8 | 4 | 0 | 4 | 3 | 2 | 2 |
| 16 | 8 | 4 | 0 | 4 | 3 | 9 | 1 |
| 17 | 16 | 2 | 2 | 9 | 5 | 2 | — |
| 18 | 6 | 2 | 0 | 3 | 2 | 4 | 1 |
| 19 | 18 | 2 | 0 | 9 | 5 | 2 | — |
| 20 | 8 | 4 | 0 | 4 | 3 | 3 | 1 |
| 21 | 12 | 4 | 0 | 6 | 4 | 2 | 2 |
| 22 | 10 | 2 | 0 | 5 | 3 | 2 | 1 |
| 23 | 22 | 2 | 0 | 11 | 6 | 2 | — |
| 24 | 8 | 8 | 0 | 4 | 4 | 5 | 1 |
| 25 | 20 | 2 | 2 | 11 | 6 | 6 | 4 |

Three earlier structures therefore transfer at different levels: Farey determinant labels give the state, the tournament root/converse lesson gives the orbit test, and integral Frobenius carries give a sharper arithmetic read. The 16→17 row shows a drop from precision 9 to 2 despite a larger labelled fibre; 24→25 goes the other way. Counting display labels alone cannot detect either change.

# Integral Smith factors of the Frobenius bipartite power bank

The [bipartite report theorem](https://github.com/eliottcassidy2000/math/blob/3ddf6aafda9fefc56cfe4f2293015ddc2cfef08e/research/erh-frobenius-semidir-power-bank-exact-rank-and-fault-distance.md) computes rank and distance over the rationals. Here are the integral obstructions, using **raw counts**, not means. They are the same for every connected bank of full-divisor-grid edges, including any spanning tree and any fault-tolerant bank. In the C_(31³)⋊C_15 example the seven nonzero factors are
```
1, 2N, 30N, 30N, 30N, 60N, 120N,   N=31³.
```
Connectedness alone does not make the order-count ledger saturated.

## Integral split and invariance under edge choice

Use the same hypotheses as the bipartite theorem, and use the full divisor grid of the two group exponents N=exp H and M=exp K. In input coordinates use f(1) and x_j=f(j)−f(1) for each other attained element order. The latter are separate coordinates for H and K since their exponents are coprime. On the power grid the base entry (N,M) is |G| f(1). Subtracting this entry from the edges (i,M) and (N,j) leaves, respectively,
```
Σ_(h∈H: ord(h^i)>1) x_ord(h^i)
|H| Σ_(k∈K: ord(k^j)>1) x_ord(k^j).
```
All other rows are integral sums and differences of these. Thus the count matrix is integrally equivalent, after discarding zero rows, to the direct sum
```
[|G|] ⊕ B_H ⊕ |H| B_K,
```
where B_X is the raw count block with the full-exponent row and the order-one column removed. The conclusion holds for any connected selected bank: choose a spanning tree. A missing edge between the two shores is the signed alternating sum of the tree path between its endpoints, with coefficients ±1, so adding it changes no integer row lattice. Tree reads can be recovered from the full-grid base and two axial differences by integral operations in the other direction. This is stronger than rational rank invariance; depending on the graph, the signs of replies needed to recover an unqueried edge can still be different.

## Cyclic factors and the example

The [cyclic raw Smith computation](https://github.com/eliottcassidy2000/math/blob/e5628644c2a57ab89858d9927535daae8864784c/research/ramanujan-frobenius-power-bank-cyclic-order-integral-smith.md) splits the identity column before reducing the positive-index Toeplitz block. For a cyclic group C_(p^a), retain the base scalar p^a separately; the remaining block has factors p−1 and a−1 copies of p^a(p−1). This distinction matters here: applying the invariant factors of the *whole* cyclic table before removing its base would give the wrong block. For cyclic composite n, tensor these already split integer reductions and discard only the all-base tensor. This is valid because the distinguished input coordinate f(1) and the full-exponent output row are represented by the tensor of their local base coordinates. Equivalently, take the total tensor matrix in local difference coordinates; on all non-base columns the full-exponent row vanishes. Convert the non-base input coordinates into f(j)−f(1) by the integral inclusion-exclusion change of basis.

For H=C_N, N=31³, the positive block is (30,30N,30N). For K=C_15, the local splits are (3 ; 2) and (5 ; 4), so its positive block has diagonal (10,12,8). The global direct-sum diagonal is therefore (15N,30,30N,30N,10N,12N,8N). Sorting its valuations separately at 2, 3, 5 and 31 produces the claimed invariant factors. For a quick control, the smallest odd dihedral case S3 gives diagonal (6,2,3), whose factors are (1,6,6): the three nonredundant powers do not give arbitrary triples of integer counts.

The [marked integral lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md) distinguishes this saturation defect from the graph-cut distance for arbitrary wrong whole reports. It is an integer matrix statement, not a claim about possible Hecke zero orders.

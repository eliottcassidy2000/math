# Prime-cycle Jordan blocks on duad torsion

The [nine-clock fifth-torsion calculation](https://github.com/eliottcassidy2000/math/blob/4f1a31d480cc2ee538b06592b98ffd998b127c47/research/ramanujan_nine_clock_fifth_torsion_irreducible_symmetry_pairing.md) gives Jordan blocks 5 and 3 for a five-cycle on six labels. There is an exact general law, including a case where two short blocks replace that single short block.

Let p≥5 be prime, n≡1 mod p, and g have b≥1 disjoint p-cycles on the labels and f=n−bp fixed labels. Set
```
F = binom(f,2),       s = (binom(n,2)−F)/p − b,
a = F−f+1.
```
On the critical group of KG(n,2) reduced modulo p, the Jordan blocks of g are:

| Condition | Blocks |
|---|---|
| f>1 | s blocks of size p, and a−2 blocks of size 1 |
| f=1 and p does not divide b | s−1 blocks of size p, and one of size p−2 |
| f=1 and p divides b | s−2 blocks of size p, and two of size p−1 |

In the last case the change is already visible at n=p²+1 when all but one point move. At p=5,n=26, five disjoint five-cycles give **58 blocks of size 5 and two of size 4**. This does not contradict the six-label result: the sum of the orbit preimage of the constant now vanishes modulo 5.

## Proof

Write D for the duad permutation space, C for unsigned point incidence, k=F_p, R=k[g]=k[T]/T^p where T=g−1, and 1_D for the constant duad vector. The marked module is ker C/<1_D>, as in the antecedent calculation; this is a mod-p statement even when the integral primary group has higher exponent. Let U=Cᵀ(point sum-zero). The map CCᵀ is −I+J mod p, invertible on point sum-zero, so D=U⊕V orthogonally; V consists of vectors whose point totals are constant. On V, ker C is the kernel of the duad total ℓ, since n is a unit and the sum of point totals is twice the duad total. Projection away from U preserves ℓ because every vector of U has total zero.

Apart from the F fixed duads the duad orbits have length p. On points, eliminating the coordinate of one fixed point identifies point sum-zero with b free R summands and f−1 trivial summands. Thus
```
V ≅ R^s ⊕ k^a.
```
This follows by cancellation of Jordan blocks in the direct sum D=U⊕V, without choosing a second incidence basis.

If f>1, a projected fixed duad has total one. Every invariant of a regular summand is a norm, thus has total zero. So ℓ is nonzero on the trivial summands and its kernel deletes one such summand (adjust regular generators by a fixed vector of total one). The class of 1_D is nonzero modulo norms in D^g, since it is nonzero on fixed duads. It remains nonzero modulo norms in V^g. It also lies in ker ℓ. It therefore removes a second trivial summand, by taking it as one of the fixed generators; the regular part is unchanged.

If f=1, V is free. The norm N=1+g+…+g^(p−1)=T^(p−1) identifies V/TV with V^g. In the original duad space a preimage of 1_D under N has sum one on every duad orbit, hence total equal to the number of orbits r=binom(n,2)/p. Such a preimage projects to one in V with the same total, and r≡b/2 mod p. Write its class as v. When ℓ(v)≠0 we can use v itself as the first free generator and make all other ones have total zero. Taking ker ℓ shortens that block to p−1, and quotienting by 1_D shortens the very same block again. When ℓ(v)=0 choose v and another generator of nonzero total. The two operations now shorten different blocks, giving two p−1 blocks instead. Since a free generator is chosen from V/TV, each basis choice lifts to a free basis over the local ring R.

Finite replay: form C over F_p on all duads, let g permute the labels, and for j=0,…,p stack the rows of C and a matrix of differences between each row of (g−1)^j and its first row. Subtract rank(C) from the rank of the stacked matrix. This equals the rank of (g−1)^j on ker C/<1_D>. The checks (p,n,b)=(5,6,1),(5,11,1),(5,11,2),(5,26,5),(7,8,1),(7,15,1),(7,15,2) all agree. In the exceptional (5,26,5) case the rank sequence is 298,238,178,118,58,0.

The [odd incidence contraction](https://github.com/eliottcassidy2000/math/blob/4076ebf00dc0b4ed76757aba6df00b18a17c3d2b/research/petersen-duad-critical-group-odd-incidence-rail_20261215.md) prices the p-adic group itself, not this Jordan decomposition. The [nine-adic endpoint register](https://github.com/eliottcassidy2000/math/blob/9a47e19599874b3170ad0c1ba614b0235e57c023/research/nine-clock-complete-nine-adic-degree-register.md) supplies a complementary example in which incidence reads the state rather than imposing its zero totals. The [hidden rank-one switch modes](https://github.com/eliottcassidy2000/abstract-structures/blob/14e2610090ef6ce9d5b085b5f79b461fdf3de166/marked-matching-walk/clean-parity-exact-hidden-mode.md) are a different, real mixing problem: their quotient also leaves some marks invisible, but their decay rates do not determine these finite-characteristic Jordan blocks. No identification with an elliptic cusp or a Gilbreath wheel is asserted.

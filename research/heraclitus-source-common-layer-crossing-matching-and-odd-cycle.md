# The exact common-layer law for two added columns

[Hadamard’s four-coordinate example](https://github.com/eliottcassidy2000/math/blob/f78bf21a161df5abc31c507f1a3ac1640d27f851/research/absolute-shtuka-source-fractional-height-common-layer-test.md) shows that equal column masses need not glue primewise layer laws. In that same ordinary marked-matrix model, the best *common* law has an exact answer for every number of equally marked coordinates, including a cycle instead of a matching at odd size.

## Setup and formula

Fix distinct integers x_0<x_1<…<x_(n−1), n≥2, and append the original columns 1 and x to the identity board. Start each layer with all but two of the coordinate axes. If the missing pair is ij, both appended columns increase rank and the resulting absolute basis determinant is x_j−x_i for i<j. Impose the same initial-axis inclusion mass 1−2/n at each coordinate, and mass 1 for each added column. Give a layer on ij probability μ_ij. Then Σ_(j≠i) μ_ij=2/n for every i. Its common arithmetic price is
```
Σ_(i<j) μ_ij log|x_j−x_i|
  = Σ_p log p · E_μ[v_p(det)].
```
The equality is exactly on the same original board; no prime can choose a different layer in this objective.

- For n=2m, the unique optimal law is uniform on the m missing pairs (i,i+m), 0≤i<m.
- For n=2m+1, the unique optimal law is uniform on the n edges (i,i+m mod n), 0≤i<n.

Thus the common price is the log of the geometric mean of the determinants on this explicit packet. The maximizing law depends only on the sorted order of x, not the gaps. These are ordinary equal-marginal rank-two layers, not general real-valued rank or the arithmetic height axiom.

## A strict crossing exchange and the fractional endpoints

Scale probabilities by n/2, so each vertex has incident edge mass 1. On four sorted coordinates a<b<c<d, the crossing pairing (a,c),(b,d) has strictly larger product of lengths than either the disjoint or the nested pairing. For the nested one, the product difference is (b−a)(d−c)>0; for the disjoint one, both crossing lengths exceed the respective disjoint lengths. Thus if any maximizing law has two supported disjoint edges that do not cross (endpoints do not alternate in the circular order), subtract a common small mass from those edges and give it to the crossing edges. This preserves all vertex masses and strictly raises the price. Every pair of disjoint supported edges in a maximizer must therefore cross.

At an extreme point of the degree-one fractional matching polytope, every component is an isolated edge of weight one or an odd cycle with edge weights one-half. Here is a direct proof. A vertex of support degree one forces its neighboring edge to have all the mass at both endpoints. Every remaining connected component has minimum support degree two. If it has more edges than vertices then the homogeneous incidence constraints have a nonzero perturbation supported there; adding and subtracting a small multiple contradicts extremality. With exactly as many edges as vertices it is a cycle; alternating perturbation excludes even cycles, and an odd cycle gives the stated weights.

A chord outside an odd-cycle component cannot cross every edge of the cycle: crossing would require that every cycle edge join opposite sides of the chord, a bipartition of an odd cycle. Therefore if an extreme optimizer has an odd cycle it contains all vertices. At even size, only an ordinary perfect matching can remain. Every chord in this matching must cross the other m−1 chords, so it cuts the remaining circular labels into equal parts; the chord joins antipodal labels. At odd size the spanning cycle is necessary. Delete the two endpoints of any one of its edges. Since they were adjacent in the cycle, the remaining m+(m−1) vertices form one path, all of whose edges cross the deleted chord. The path alternates sides, so their sizes are m and m−1. The chord spans m or m+1 cyclic positions. The only n edges of this type form a single cycle, because gcd(m,2m+1)=1. This identifies every maximizing extreme point, hence the maximizing law itself.

An exact sanity check enumerated all disjoint edge/odd-cycle extreme supports for n=2,…,8 and 20 integer lists per size. Squaring the objective weights relative to the scaled polytope gives integer products (each isolated edge twice and each cycle edge once). The claimed packet was the unique maximum in all 140 cases and 36,520 exact product comparisons.

## The gluing loss can grow without adding coordinates

Keep n=4 and take x=(0,u,v,u+v) with u=2^a<v=3^b. All original marks remain on the same board. The two separate primewise optimum prices are a log 2 and b log 3: complementary pairs of distance u carry the 2-adic test, those of distance v carry the 3-adic test, and the remaining distances v±u are coprime to both 2 and 3. In contrast the common optimum, even charging all prime factors, is exactly log v, from the crossing pair packet. Hence the loss versus independently optimizing the two primes is a log 2, unbounded at fixed board size. Choosing b minimal above 2^a makes the ratio of common to independently optimized prices tend to one-half. This gap is not obtained by multiplying every determinant by a fixed common factor; gcd(u,v)=1.

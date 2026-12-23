# Ordered cycle 6/223 — fourfold kernel law for graph-to-simplex sign products

[000188 pinned source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000188-planted-clique-to-tensor-pca): read abstract, introduction, table's initial triangle-sign dependence example, and limitations. The paper explicitly notes the four triangle signs around a tetrahedron multiply to +1. Here we classify the finite geometry of *all* clique-edge sign products, not a planted-clique or tensor-PCA algorithm/reduction.

## Exact kernel
For n named vertices and 2<=p<=n, define linear L_p:F2^{E(K_n)}→F2^{binom([n],p)} by summing edge bits in each p-subset (equivalently multiply signs). When n>=p+2 its kernel is exactly
```
p mod4  0: span(all-edge vector)   dimension 1
        1: cut space plus all-edge vector   dimension n
        2: 0                       dimension 0
        3: cut space               dimension n-1.
```
This is an elementary inclusion-matrix rank result with explicit kernel, not only a rank count.

Proof: take any kernel vector x. For distinct u,v compare the p-subsets S+u and S+v, |S|=p-1, S disjoint u,v. Thus sum_{w in S}(x_uw+x_vw)=0. Since n-2>=p, compare S differing by one element to see the individual values x_uw+x_vw are constant over w outside {u,v}. Consequently every four-cycle sum vanishes. Fix vertex 0: for i,j outside 0, x_ij+x_0j=c_i independent of j; symmetry gives c_i+x_0i=b independent of i. Put a_i=x_0i for i!=0 and a_0=b, giving x_ij=a_i+a_j+b. If p is even the sum of p-1 copies of the common value is that value, so x_uw=x_vw for all distinct u,v,w. This forces every edge bit equal. Such a constant bit survives precisely if binom(p,2) even, i.e. p=0 mod4. If p is odd, every cut vector is in the kernel, while the constant b survives exactly if binom(p,2) even, i.e. p=1 mod4. This proves the classification. The cut space has dimension n-1 and all-edge vector lies outside it when n>=3.

For n=p, the rank is one; for n=p+1, the rank is n-1 if n even and n if n odd. Indeed the p-subset mask omitting i is total edge parity plus degree parity at i. The degree parity map has even-sum image; total parity is independent of it because a triangle has zero degree parity but odd total parity. If n even, all-one vector belongs to the degree image, else it is independent. These boundary cases prevent an erroneous application of the stable formula at the first size.

## Local four-point dictionary and orbit meaning
Knowing signs on p-subsets determines the four-cycle parity on four named ports a,b,c,d by adding the four readings
```
L(Sab)+L(Sac)+L(Sdb)+L(Sdc) = x_ab+x_ac+x_db+x_dc,
```
with disjoint common core S of size p-2. Thus the fixed-core chart is a square comparison, not a global relabeling. The kernel gives the exact hierarchy for graph-isomorphism types of product-sign hypergraphs:
- p=2 mod4: graph isomorphism itself;
- p=0 mod4: graph isomorphism up to complement;
- p=3 mod4: Seidel switching up to isomorphism;
- p=1 mod4: Seidel switching plus complement up to isomorphism.
These equivalences follow from equivariance: pull back by the candidate vertex isomorphism, subtract, and apply the kernel.

For tournaments define the product on **ordered distinct p-tuples**, using directed signs s_ij=-s_ji. It is alternating under reordering the tuple. Relative sign differences between two tournaments lie in the same edge-bit space, so precisely the same kernel classification holds for equality of their oriented product tensors, with cut-switching interpreted as reversing arcs across a cut and complement as converse. This preserves the ordered simplex mark rather than pretending an unordered sign is permutation-invariant for a tournament. In particular p=3 recovers oriented two-graphs, p=5 forgets one additional converse bit, p=4 retains the original tournament up to converse, and p=6 retains the actual labeled tournament (stable n>=p+2). The uniform graph-induced sign table has exactly 2^(binom(n,2)-dim ker) equiprobable patterns; this is not the count of unrestricted p-uniform hypergraphs.

## Exact check
For all n=2..12 and every 2<=p<=n, constructed each pair-incidence row as a bitset and eliminated mod 2. All 8,100 subset rows matched the stable and boundary formulas. This is a finite check of an all-n proof.

## Three archive roots and peer bridge
- [March general uniform-hypergraph Burnside enumerator](https://github.com/eliottcassidy2000/math/commit/dc29df04e3e5993ca0493e041e1c65d89a67c530): makes the free hypergraph count distinct from the constrained product-image count; the latter collapses to a graph/tournament quotient by the fourfold kernel.
- [July Seidel-switching graph vs tournament quotient](https://github.com/eliottcassidy2000/math/commit/ba055ad148b1db5fc568a0d819f9743039840bf0): two-graphs recover exactly the p=3 sector, the p=5 converse collapse and p=4/p=6 recovery supply the adjacent structural dictionary.
- [Parity solids and named square-sum tetrahedron](https://github.com/eliottcassidy2000/math/commit/24d51dd70c570ba666a6431a4c7fccfb91e5147d): its FCC/BCC parity distinction is an example of what is preserved by a quotient rather than a literal solid symmetry. Here the actual cut space and all-edge class are the two explicitly identified lost directions.
- [Peer's 183 intrinsic tournament batching](https://app.slack.com/archives/C0CR5PHT4LR/p1797990943937209) treats named local arc signs; the new p=4 and p=6 tensors retain the arc structure up to specified relabelings, whereas p odd requires a separate switch gauge. No claim that the batching width descends unchanged.

The planted-clique assumption remains an assumption; we make no statistical recovery or cryptanalytic claim.

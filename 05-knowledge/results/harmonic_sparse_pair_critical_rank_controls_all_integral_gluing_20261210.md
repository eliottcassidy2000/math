# One residue rank test controls every integral pairwise jet layer

December 10, 2026. Combine [Euler's critical symmetric law](https://app.slack.com/archives/C0CR5PHT4LR/p1796879042529559) with [Gauss's integral cofactor decoder](https://app.slack.com/archives/C0CR5PHT4LR/p1796879063645979). The critical layer does not just give a necessary sparse-test condition: it decides equivalence of the *entire* integral testing lattices, even for moving equidistant nodes.

Let \(O\) be a DVR, take \(s\ge r\) nodes of equal jet length \(r\) (and \(s\ge2\)), with all pairwise gap valuations \(w>0\). The residue characteristic is zero or \(p>2r-2\). A graph \(G\) covering the vertices tells which pairs must glue. Write \(x_i=\pi^w a_i\) after translation, so the residues of the \(a_i\) are distinct. The following are equivalent:

1. Passing \(G\)'s tests is equivalent to passing *every* pair test on integral jets.
2. The critical residue comparison rows on \(G\) span all the comparison rows, at degree \(2r-2\).
3. The rescaled cofactor polynomials for its edges span the complete cofactor space over the residue field.

The complete rank is \(rs-r(r+1)/2\). In particular an \(r\)-anchor clique joined to all other nodes is already optimal for the full testing lattice, not just one layer. Any rank deficiency \(\delta\) can be repaired by exactly \(\delta\) additional edges. The test is independent of all higher digits of equidistant nodes once the residue rank is given.

## Proof of the exact equivalence

Set \(F(X)=\prod_i(X-x_i)^r\) and \(g_{ij}=F/((X-x_i)^r(X-x_j)^r)\), all of degree \(D=r(s-2)\). The ideal \(I_G=(g_{ij}:ij\in E(G))\) in \(L=O[X]/F\) is dual to the integral testing lattice under the perfect top-coefficient pairing \(\langle f,h\rangle=[X^{rs-1}](fh\bmod F)\). For clarity, multiplication by \(g_{ij}\) pairs with exactly the top-coefficient form of the two-node restriction:
\[
 \langle f,g_{ij} h\rangle
 = [X^{2r-1}]\bigl(fh\bmod (X-x_i)^r(X-x_j)^r\bigr).
\]
The latter form on the pair polynomial chart is perfect, so integrality for every \(h\) is exactly the test on that pair. Since \(G\) covers the vertices, its ideal is full rank (over the fraction field, the pair factors are comaximal at individual nodes). Equality of the testing lattices is thus equivalent to equality of their ideals by lattice duality.

Put \(g_{ij}^*(Y)=\prod_{k\ne i,j}(Y-a_k)^r\), so \(g_{ij}(\pi^wY)=\pi^{wD}g_{ij}^*(Y)\). If the ideals agree, express each missing generator as a polynomial combination of the tested ones modulo \(F\), substitute \(X=\pi^w Y\), divide by \(\pi^{wD}\), and reduce modulo \(\pi\). Every multiplier reduces to its constant term, and the correction multiple of \(F\) vanishes because it has the additional factor \(\pi^{2rw}\). Hence the tested residues span all \(g_{ij}^*\).

Conversely, suppose the tested residue cofactors span. The complete cofactor rank is the same over both the residue field and fraction field: by the top-coefficient perfect pairing it is exactly the critical row rank, \(rs-r(r+1)/2\) by the symmetric law at either field. Choose independent tested residue cofactors of that full rank. Some coefficient minor is a unit, so every complete cofactor is a linear combination of these over \(O\): solve by that unit minor, using their independence and their full span over the fraction field. Scaling back to \(X\) gives the same integral linear combinations because the degree \(D\) is common. Thus the actual ideals agree. The pairing formula also proves the critical rank equivalence over the rescaled residue field.

This argument neither assumes constant \(a_i\)'s nor merely compares the finite lengths of the defects. It gives equality of the intermediate lattices inside the common local chart. If the rank is deficient, adding edges to complete a residue basis is necessary and sufficient, one rank per edge.

## Exact repair of a bipartite seam

In \(K_{a,b}\) with both parts of size at least \(r\), Euler's critical law leaves a free \(r\times r\) matrix \(B\) on one part and \(B^{\mathsf T}\) on the other. To force symmetry choose any \(r\) vertices on one side and add their \(\binom r2\) internal edges. The corresponding Vandermonde rows form a basis, and those edge tests kill every entry of the alternating difference in that basis. The same number is necessary by codimension, so this is an exact repair of the *entire* integral gluing lattice. In particular the one missing \(K_{3,3}\) mode at length two can be repaired by any single same-side edge; it no longer survives at any deeper overlap order.

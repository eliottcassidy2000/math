# A tournament up/down spectrum with an integral seam detector

This extends the [palette orbit calculus](https://github.com/eliottcassidy2000/math/commit/595586639793ad2fd823853b6468f9a17e942d06) from product charts to the actual metagraph nodes and their transport maps. The integral test below is a finite comparison model, not an absolute shtuka or a proof of Roth.

## 1. The metric is the orbit-weighted vertex-refresh spectrum

Let C be a palette of p colors with a reversal involution iota; a map on ordered pairs obeys x_ji=iota(x_ij). Fix b individually marked vertices, and permute the n free vertices. Write a_n for the number of orbits; one may also fix the entire labeled marked subgraph. Put the pushforward of the independent uniform edge law on the orbit set. In particular a node with automorphism group G has mass proportional to 1/|G|, not constant mass.

Let P_n take a function on the n+1 free vertex level to a function on the n vertex level by averaging the independent new star. Its adjoint averages over deleting one of the n+1 free vertices. On level n, let K_n delete a uniformly chosen free vertex and replace its entire star by independent colors. The nonzero eigenvalues of P_(n-1) and its adjoint composition on level n, and all the eigenvalues of K_n including zero, are given by

    eigenvalue of K_n: 1-r/n, multiplicity a_r-a_(r-1), 0<=r<=n,
    a_(-1)=0.

More precisely K_n=P_(n-1)^*P_(n-1), and the convention for n=0 is the identity. The other composite P_n P_n^* equals (I+n K_n)/(n+1). Its smallest eigenvalue is at least 1/(n+1). More generally averaging an n-to-m extension, m>=n, has singular values
    sqrt(binomial(n,r)/binomial(m,r))
with the same multiplicities, with a kernel of dimension a_m-a_n. Thus the next node count equals the current count plus the nullity of the wider-level refresh; the previous node count is its rank. The nullity is the exact number of genuinely new real directions, not a count of distinct vertex-deletion decks.

Proof. On one edge split real functions orthogonally into constants and mean-zero functions. Expand in tensor products by active edge sets. An exact support of size r means the active edges touch exactly r free vertices, irrespective of how many marked vertices they touch. Refreshing free vertex v kills this tensor precisely when v is touched. Relabeling respects the splitting. For each r, every invariant tensor at level r having all r free vertices touched extends by summing identically transported copies over the r-subsets of any higher level, and every invariant tensor with exact support size r is obtained uniquely this way. Hence those dimensions are independent of the higher level and telescope. The norm of the sum is sqrt(binomial(n,r)) times the one-support norm because distinct vertex supports are orthogonal; extension averaging simply discards every term meeting the new vertices. This proves also the multistep singular values and their sharpness.

For ordinary tournaments the unrooted counts at orders 0 through 6 are 1,1,1,2,4,12,56. With one vertex marked, counts by total orders 1 through 6 are 1,2,4,12,48,296. Thus the original 4 and 12 perspectives are followed by **48**; their genuinely new rooted directions are respectively 2, 8 and 36. At total order 5 the zero mode has multiplicity 36 and the other modes, from exact free support sizes 0,1,2,3, have multiplicities 1,1,2,8. This identifies which part of the breakdown is lost by deletion.

One can evaluate the counts with no graph classification: for each permitted vertex permutation take cycles O of its induced permutation on unordered edges. If transporting the orientation around O reverses its representative, that cycle contributes f=|Fix(iota)| fixed color choices, otherwise it contributes p. Average the product over the group. Conditioned fixed marked edges are excluded from this product. An odd prime vertex cycle F, including each of the five Fermat primes, has (F-1)/2 edge orbits of length F on its internal pairs, all untwisted. Consequently its support-weighted trace on those internal edges is (1+(p-1)t^F)^((F-1)/2), selecting mean-zero active edges by t. The orbit mechanism is exact; it is shared by every odd prime, so the Fermat refinement is in the independent doubling order (exactly 2^(j+1) for F=2^(2^j)+1), not in the edge orbit length alone.

## 2. A Smith seam with the same marked frame at every place

Let V=Z^C, W=ker(sum:V->Z), and L=Z*1+W inside V. The real constant/contrast frame above becomes an integral sublattice of index p. For a specified edge set A, let L_A be the tensor lattice imposing L on edges in A and V on the others. Assume iota has a fixed color c0, as it always does for odd p. In the integral frame V=Z e_(c0) direct sum W, one has L=p Z e_(c0) direct sum W: the sum of 1 is p, and 1-p e_(c0) is in W. This frame is reversal-equivariant; no division by the vertex-group order is required over Z. It is not asserted to be orthogonal.

In the tensor summand indexed by S, choose Z e_(c0) on S and W on all other edges. L_A in that summand is just p^|A intersection S| times the full tensor lattice. Thus the two local lattice tests L_A and L_B do not, in general, impose the joint lattice condition L_(A union B). The exact excess quotient

    (L_A intersection L_B)/L_(A union B)

has on S a copy of Z/p^j for each of the (p-1)^(E-|S|) marked directions, where

    j=min(|S intersection (A minus B)|, |S intersection (B minus A)|).

This is the pair-of-pants gluing rule for these comparison modules. Shared edges are paid for once; two private seam requirements can agree locally and still miss a mixed direction. In particular two disjoint singleton seams leave one hidden factor p in the rank-one mixed slot (with W on any other edges), even though both local tests hold. A third cuff can use the exact mixed exponent, without re-picking the mark at each prime. For any family of seams, replace the exponent by |S intersection union A_i| - max_i |S intersection A_i|. This also proves independence of the parenthesization when one carries the actual lattice rather than merely the local acceptance flags.

For a permutation group G preserving A and B and the marked data, these formulas descend to invariant lattices by grouping S into its G-orbits. Each block is a fixed-exponent scalar multiple of one free invariant lattice; taking invariants does not require exactness of a torsion invariants functor. More generally the Smith exponent generating polynomial for L_all^G in V_tensor^G is

    (1/|G|) sum_(g in G) product_(edge cycles O of g) [ t^|O| + w(O) ],
    w(O)=p-1 on untwisted cycles, f-1 on twisted cycles.

The exponent of t is the exponent in the integral invariant factor; for a composite p this is an invariant factor p^j, not a prime valuation. To prove the count, grade the equivariant tensor frame by |S|. The cyclic tensor trace on a cycle contributes t^|O| from the fixed e_(c0) slot or the trace on W, namely p-1 or f-1. Average over G over Q to count ranks, then use the integral scalar-block decomposition already proved. At t=1 this recovers exactly the orbit count from the real metagraph. For p=3, one neutral color and an opposed pair on three unmarked vertices, the seven comparison directions have polynomial 2+3t+t^2+t^3. In particular the two real invariant directions of exponent zero do not exhaust the integral gluing information. The binary refresh theorem still holds, but this simultaneous integral frame is not claimed for fixed-color-free reversal.

## 3. Why this is an arithmetic test instead of a height theorem

The comparison provides a single marked integral frame, exact divisibility after gluing, and a real extension operator with norm at most one in the orbit-probability metric. These are three different observables. The uniform norm of a conditional expectation does not bound the height of an individual integral lift: in one scalar frame a vector in p^j Z can still have minimum nonzero height p^j. A candidate absolute geometry should reproduce the mixed exponent in this toy model, and additionally give arithmetic control of the actual rational vectors in a fixed object. That latter control is what the earlier elliptic/Roth test asks for, and it does not follow from the finite metric.

The [marked pants holonomy](pants_boundary_holonomy_20261011b.md) motivates retaining the seam rather than only the cuff projection. Three distinct archive transfers: [reciprocal-binomial phase energy](https://github.com/eliottcassidy2000/math/commit/c95317c1432fabed103c53790449faef0dfc708b) suggests looking for binomial normalization of orthogonal support copies; [three-representation short-gap sparsity](https://github.com/eliottcassidy2000/math/commit/9b2b0b0c3670cb6b769cf9bae5f3bddc718b9d28) suggests tracking the same orthogonal support across sizes, not choosing new favorable windows; [fractional prime-budget incidence](https://github.com/eliottcassidy2000/math/commit/19cf48c190ae26a07f105d2791e80cc03b8ae973) suggests deliberately separating shared and private seam demands. Here those analogies become exact by diagonalizing on the marked tensor slot.

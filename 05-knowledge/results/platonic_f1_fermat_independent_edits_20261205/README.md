# One support-counting construction for Platonic numbers and the Fermat ladder

This builds on the [Platonic barycentric model](../pollock_platonic_barycentric_space_20261204/README.md), the [odd-square prime window](../collatz_golden_carriers_20261004.md), and the [reversed-arc Fermat family](../five_core_web_20261111/history/INCIDENCE_AND_HISTORY.md). The synthesis concerns what is counted; neither additive coverage nor primality follows from having the model.

## 1. The 1,2,5 to 2,3,11 dictionary is exact, but is a ranking

The three merged four-vertex metagraph nodes carry 1, 2, and 5 tilings. Their prime ranks give \(p_1=2,p_2=3,p_5=11\). The older arithmetic selector independently gives exactly these primes: \(2p\) is strictly below the next odd square above \(p\). The window \((1,9)\) gives \(2,3\); \((9,25)\) gives \(11\). From the window \((25,49)\) onward the doubled lower odd square already exceeds the upper odd square. This ranking does not transport a metagraph edge into arithmetic, and it is not an assertion that 11 is a Fermat prime. The three loads are also Catalan numbers \(C_1,C_2,C_3\), not an identification of tiling moves with Catalan recursions.

## 2. A common two-parameter support space

For a finite simplicial complex \(\Delta\), let \(X_\Delta\) be the union of coordinate projective subspaces corresponding to its facets. It is cut out by the squarefree nonface monomials. A nonempty face of size \(j\) supports exactly \((q-1)^{j-1}\) projective points over \(\mathbb F_q\): choose all nonzero entries, then quotient by common scaling. Put
\[
 Z_\Delta(q)=\sum_{\varnothing\ne\sigma\in\Delta}(q-1)^{|\sigma|-1}.
\]
The formal evaluation at \(q=1\) leaves exactly the vertices. No ordinary field of cardinality one is needed. If \(h_k\) counts degree \(k\) monomials whose support is a face, then their series is
\[
 \sum_{k\ge0}h_kz^k=1+\frac{z}{1-z}\,Z_\Delta\!\left(\frac1{1-z}\right).
\]
Indeed a fixed nonempty support of size \(j\) contributes \((z/(1-z))^j\), since each exponent is positive. These are two counting functions of the same support geometry.

For a regular solid, choose a vertex and cone over pulling triangulations of facets not containing it. This is the earlier barycentric model, an instance of [pointed triangulations for polytope numbers](https://arxiv.org/abs/1206.0511). With \(V\) vertices and \(c\) tetrahedral chambers, the face counts of the ball are \((V,2V+c-3,V+2c-2,c)\), and hence
\[
 Z_\Delta(q)=1+q+bq^2+cq^3,\quad b=V-c-2,
 \qquad
 P(n)=h_{n-1}=n+b\binom n2+c\binom{n+1}3 .
\]

| solid | \(V\) | \(b\) | \(c\) |
|---|---:|---:|---:|
| tetrahedron | 4 | 1 | 1 |
| cube | 8 | 0 | 6 |
| octahedron | 6 | 0 | 4 |
| icosahedron | 12 | −5 | 15 |
| dodecahedron | 20 | −9 | 27 |

The cube/octahedron dual pair is special: both have no \(q^2\) coefficient, so their counts are insensitive to changes in the quadratic readout \(\sum\binom{n_i}2\) if the other two readouts stay fixed. By contrast, the negative \(q^2\) coefficients prohibit a uniform affine-space paving of these icosahedral and dodecahedral support schemes (a finite paving by ordinary affine spaces defined over a finite field and compatible with its extensions would give a polynomial with nonnegative coefficients). The torus-support strata still exist.

## 3. A single edge contains the Fermat ladder and an exact tournament bijection

On any one edge the space is \(\mathbb P^1\), with \(q+1\) points. At \(q=2^{2^j}\) its cardinality is the Fermat number \(F_j\). This is an actual nested field tower \(\mathbb F_{2^{2^j}}\), and the cyclic norm-one subgroup of \(\mathbb F_{q^2}^\times\) acts regularly on the projective line for these even \(q\): it has order \(q+1\), and meets the scalar subgroup in the identity. Regularity is not primality.

There is a matching tournament of order \(m+2\): start transitive, reverse only the extreme arc, and put \(q=2^m\). The unique path not using the reverse arc corresponds to the point at infinity. All other paths independently assign each of the \(m\) interior vertices to the increasing run before the back arc or the increasing run after it. This identifies them with the affine \(q\) points after choosing a binary basis. It is a bijection of counted objects, not a claim that projective rotations are tournament automorphisms.

The spherical geometry filter is different. For a regular polyhedron with face size \(p\) and vertex valence \(r\), Euler and the incidence identities give \((p-2)(r-2)<4\). The five integer pairs are \((3,3),(4,3),(3,4),(3,5),(5,3)\). Thus only the smallest two Fermat primes 3 and 5 appear as odd face or link sizes, alongside the even size 4. The restriction comes from curvature, not from a primality proof. The large Fermat rungs remain in the edge tower. In fact the regular (F_j)-gon is straightedge-and-compass constructible iff (F_j) is prime: Gauss–Wantzel would require a squarefree product of Fermat primes, and the Fermat numbers are pairwise coprime, so a composite rung cannot be a product of primes from other rungs. Only five Fermat primes are known, and the point count and tournament bijection apply equally to composite rungs.

## 4. Exact local edits spanning the three independent solid counts

Use the order \((T,C,O,I,D)\). The old isolated tetrahedral edit at 70 is the first case of a three-row family. Two further examples generate infinite Pell families. Each keeps the indicated other two totals fixed and uses three positive rows on both sides.

| targeted change | before → after (indices) | change vector |
|---|---|---|
| tetrahedral +1 | \((2,3,6)\to(1,5,5)\) | \((1,0,0,-5,-9)\) |
| octahedral +2 | \((132,133,6)\to(124,140,13)\) | \((0,0,2,16,24)\) |
| cubic +2 | \((58,69,9)\to(64,64,4)\) | \((0,2,0,-4,-4)\) |

**Tetrahedral.** For \(d\ge2\) take
\[
 (d^2-d,d^2-1,d^2+d)\to(d^2-d-1,d^2+1,d^2+d-1).
\]
The index sum and cube sum stay fixed and the square sum grows by 2, by direct expansion. Thus \(C,O\) remain fixed by \(3O=2C+\sum n_i\). Only the \(b\)-readout changes, by one; the whole change vector is literally the \(q^2\) column above. Appending any two unchanged positive singleton indices gives a five-term handoff.

**Octahedral.** Set \(X=3s+2,\ Y=2d\) and impose \(X^2-3Y^2=52,\ X\equiv8\pmod {24}, Y\equiv2\pmod4\). Set
\[
 a=(7s+2)/8+4,\quad b=(s+d-7)/2,\quad c=(s-d-7)/2 .
\]
Make the change \((a,b,c)\to(a-8,b+7,c+7)\). With midpoint coordinates \(A=a-4,B=b+7/2,C'=c+7/2\), the conditions reduce to \(8A=7(B+C')+2\) and \(d^2=3s^2/4+s-4\). The index, square, cube changes are \(6,-4,0\). Begin with \((X,Y)=(440,254)\) and multiply \(X+Y\sqrt3\) repeatedly by \(97+56\sqrt3\). This is a unit of norm one preserving both congruences. For \(s\ge146\), the relation gives \(0<d<s-7\), so indices stay positive. The first octahedral increase is \(3101971\to3101973\), with \(T,C\) unchanged.

**Cubic.** Set \(X=2s+1,d=Y\) with \(X^2-6Y^2=9,\ X\equiv3\pmod {12},Y\) even. Set
\[
 a=(5s+1)/6+3,\quad b=(s+d-5)/2,\quad c=(s-d-5)/2 .
\]
The change \((a,b,c)\to(a-6,b+5,c+5)\) has index, square, cube changes \(4,-2,-2\), using \(3d^2=2s^2+2s-4\) and the analogous midpoints. Reverse it for +2 in the cube total. Start from \((X,Y)=(147,60)\) and multiply \(X+Y\sqrt6\) by \(5+2\sqrt6\) repeatedly; this preserves norm and congruences. When \(s\ge73\), \(d<s-5\), so all entries stay positive. The first cubic increase is \(524350\to524352\), with \(T,O\) unchanged.

As a lattice, changes of \((T,C,O)\) generated by equal-budget moves are exactly \(C\equiv O\bmod2\): every individual term has this parity, the three axis moves give \(1,2,2\) separately, and the positive one-slot move \(1\to2\) supplies the odd-odd class. The remaining projections follow from \(I=8O-5T-2C\), \(D=12O-9T-2C\). On disjoint assigned triples, the three edits can be turned on and off independently. This is a local positive construction, not unrestricted absolute reachability.

## 5. The budget boundary

The common support space explains why there are five polynomials and why the edits transfer; it does not determine their additive bases. In particular the historical bounds 13 (icosahedral) and 21 (dodecahedral) are false. The optimal corrected bounds are [15 and 22](https://arxiv.org/html/2608.08019v1), the nine-cube bound is classical, and the global five-tetrahedral and seven-octahedral targets are not proved here. [Brady](https://arxiv.org/abs/1509.04316) gives the seven-term octahedral tail. The three-row tetrahedral family plus two free singleton rows hits at most \(O(N^{5/6})\) heights up to \(N\), because \(d=O(N^{1/6})\) and each free index is \(O(N^{1/3})\). The gain is exact independent local control; closing Pollock needs more families or a mechanism for selecting an arbitrary absolute height.

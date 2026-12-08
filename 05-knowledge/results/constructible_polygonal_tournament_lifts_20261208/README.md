# Polygonal layers as cycle lengths: an effective geometric test and a tournament lift

There are two polygons to keep apart. An **s-gonal number** is a numerical layer count \(P_s(k)=k+(s-2)\binom{k}{2}\). The second polygon has **that many sides**; its primitive trace is the one in the [odd-cycle golden compiler](../odd_polygon_golden_trace_compiler_20261208/README.md). The dual question is whether a polygon grown by the first rule lands at a length constructible by the second. No claim is made that an s-gonal lattice arrangement is literally a regular s-gon with lattice vertices. The tournament construction below uses exactly the singleton and pair addresses of the numerical rule.

## 1. Finite layers for every s, without assuming a last Fermat prime

By [Gauss–Wantzel](https://hrj.episciences.org/8925/pdf), an odd length greater than one is constructible exactly when it is a product of distinct Fermat primes. Put \(F_j=2^{2^j}+1\), using the sequence of ALL Fermat numbers, prime or not. The telescoping identity
\[
\prod_{i<j}F_i=F_j-2
\]
is the key geometric/arithmetic bridge. It is stronger here than a list of the five known primes.

For an odd constructible \(P_s(k)>1\), factor it as AB with positive integers. For odd s put d=s−2; the factorizations are:
* k odd: A=k, B=1+d(k−1)/2, with 2B−dA=2−d;
* k even: A=k/2, B=2+d(k−1), with B−2dA=2−d.

For even s write h=(s−2)/2; odd P forces k odd and we take A=k, B=1+h(k−1), with B−hA=1−h.

Both A and B must be odd squarefree products of Fermat primes, with no overlap. Let F=F_j be the largest factor of AB. If F divides B, the parametrization B=bF, A=(F−2)/c is forced, where c is an odd integer. Indeed A uses only smaller Fermat factors, so divides the product of the smaller full list. Also b|c because its smaller primes do not occur in A. If F divides A instead, exchange these roles. In particular the factor holding F is necessarily the larger one: it is at least F, while the other is at most F−2.

**Triangles.** For odd k>1, A>B and the equation is 2B=A+1. Write A=aF, B=(F−2)/c. Then (2−ac)F=c+4, forcing ac=1, hence F=5 and k=5. For even k, B=2A+1>A, giving (bc−2)F=c−4. Odd bc=1 gives c=b=1 and F=3, k=2. If bc>=3 and c=1 the right side is negative; if c>=3 the left side is at least 3(c−2)>c−4. Thus **3 and 15 are the only nondegenerate constructible odd triangular lengths**. For squares s=4 the only odd squarefree square is 1. Hexagonal lengths reduce to triangular ones by \(P_6(k)=P_3(2k-1)\), leaving 15 as the only nondegenerate constructible odd hexagonal length.

**Every larger type.** For odd s>=5 and even s>=6, B>A for k>1. Write the appropriate equation as α B−β A=−γ with γ>0. Substituting F=cA+2 gives
\[
(\beta-\alpha bc)A=2\alpha b+\gamma .
\]
Consequently β−α bc is a positive integer, and b|c implies \(\alpha b^2\le\beta-1\). Hence
\[
A\le\gamma+2\sqrt{\alpha(\beta-1)}.
\]
In particular \(k\le 2(s-4+2\sqrt{2(s-2)})\) for odd s>=5, and \(k\le h-1+2\sqrt{h-1}\) for even s>=6. This is an unconditional **linear-in-s cutoff**. There is also an inverse classifier: given an odd constructible length N, take each split N=AB of its Fermat factors and evaluate the displayed equations for k and s, rejecting nonintegral or wrong-parity answers. Both directions use the same factor split. No unknown Fermat prime can create a new layer above this bound.

Controls: triangles k=2,5 give 3,15; pentagons k=2,6 give 5,51; hexagons k=3 give 15; the 27-gonal k=5 layer gives 255. Each list in the replay is exhaustive at the reported s by the bound, not by assuming the known Fermat list is complete. The looser integer bounds in the replay still keep all its tested layers below \(F_5=2^{32}+1\), so it is enough to check prime factors from F_0 through F_4. Notice how 15 has different forward addresses: triangle layer five, hexagon layer three, 15-gon layer two. Its own regular polygon still has just one primitive signed trace polynomial \(G_{15}\).

There is also a binary form of the geometric test: \(\prod_{j\in S}F_j=\sum_{U\subseteq S}2^{\sum_{j\in U} 2^j}\), with no carries because the exponents are distinct. The occupied binary positions form a Boolean subcube in the addresses of the powers of two. Constructibility asks that those factor labels actually be prime; the same no-carry identity for an arbitrary subset of Fermat numbers cannot check that part. The polygonal layer is quadratic in k and the construction address is multiplicative in prime factors. Their collision is the cutoff theorem, not an identification of the two operations.

## 2. A functor from old tournament vertices and pairs to the polygonal layer

Let d=s−2. From a marked k-vertex tournament T build \(\mathcal P_s(T)\) as follows:

* For each vertex u keep an anchor u. For each old arc u→v add d ordered sites with marked address (u,v,r), 1<=r<=d.
* Bucket sites by their first name u, with the anchor in its own bucket. Between different buckets, orient all comparisons by the old comparison of their owners.
* Inside the u-bucket, the anchor beats all sites. Orient the fibers for distinct heads v,w by the old v↔w comparison; within one head use increasing order in r.

This is an actual tournament, not an analogy by total. It has exactly \(k+d\binom{k}{2}=P_s(k)\) vertices. Restricting an expanded board to a subset of old vertices **and all addresses supported there** gives the expansion of the restricted tournament. Thus adding one old vertex extends the marked board by exactly \(1+dk\) fresh sites, with no change to the old expanded board. A marked relabelling is equivalent to a relabelling of the parent, since the ordered head fibers have no independent automorphisms. A transitive parent produces a transitive expanded board. This construction is defined whether or not the resulting length is constructible; angle construction is an independent test on the vertex count.

For a regular carousel C_k (k odd), each out-neighborhood in cyclic order is transitive. Therefore
\[
\mathcal P_s(C_k)=C_k[TT_{\,1+d(k-1)/2}],
\]
an actual uniform tournament substitution. Its inherited label clock rotates k buckets. That is different from drawing all \(P_s(k)\) vertices on one long carousel, whose clock rotates every site. This is a transparent instance where knowing the growth equation does not tell us the appropriate clock.

## 3. Infinite tournament lifts with the same long-circle clock

Whenever an odd polygonal length N factors as coprime odd primes \(p_1,\ldots,p_r\), one may also put carousels in nested lexicographic order \(C_{p_1}[C_{p_2}[\cdots]]\). Choose the shape of the first differing coordinate to decide an arc. Translation by one on each prime coordinate gives an actual automorphism of order N; by CRT it is a single cycle on all labels. It has exactly the same marked first-Fourier-plane angle and primitive trace \(G_N\) as the long carousel. The **tournament** still differs.

For proof, any directed carousel C_N on N=2m+1>=3 has no proper nontrivial module. If a module contains 0 and d with 1<=d<=m after a rotation and possible reversal of the pair's naming, then the point m+1 distinguishes them and must also belong to the module. The pair 0,m+1 is at shorter cyclic distance m, and such a pair is distinguished by every other vertex (their out-neighbor intervals are disjoint and cover all outside vertices). Hence the module is the whole graph. The lex lift instead has proper modules given by its nested buckets. Moreover independent rotations in the different child modules give an explicit iterated wreath subgroup of order
\[
p_1\,p_2^{p_1}\,p_3^{p_1p_2}\cdots p_r^{p_1\cdots p_{r-1}}.
\]
Every such group order divides H, because a vertex permutation fixing an ordered Hamilton path must fix every vertex. These are structurally growing lower bounds on divisibility, not a comparison of period lengths. All odd products admit this argument, whether or not their factors are Fermat.

At the triangular/hexagonal length **15**, the replay gives four literal tournaments:

| Tournament | Meaning | Hamiltonian paths |
|---|---|---:|
| C15 | one long circular order | 198,464,295 |
| C3[C5] | triangle outside, five-label modules inside | 193,215,375 |
| C5[C3] | pentagon outside, triangle modules inside | 197,030,475 |
| C5[TT3] | pair-address lift of the pentagon under triangular growth | 173,103,045 |

The first three admit the same labelled single-cycle return of length 15. The second and third have the indicated 375 and 1215 wreath subgroup divisors. The fourth is the marked growth construction at k=5, and its canonical inherited rotation is the five-bucket one. The geometry and the number of sites do not uniquely determine a Hamiltonian readout. This is a stronger counterexample than equating two different raw counts. Also note the separation from Chan–Pak: 9 does not give a constructible regular polygon, yet two ordered disjoint triangle blocks give H=9. Thus the polygonal criterion is not an obstruction theorem about Hamiltonian counts such as 7 and 21.

## 4. Recursive Hamiltonian reading of the lift, rather than just its size

The substitution can be evaluated without enumerating permutations of the expanded tournament. Let \(c_j(B)\) count covers of block B by j labelled **nonempty** directed paths; the all-slot count gives it by inclusion–exclusion, \(c_j=\sum_{a=0}^j(-1)^{j-a}\binom ja P_a(B)\). An expanded Hamiltonian path yields a walk of block names after compressing consecutive equal names. If the walk uses name u exactly r_u times, the r_u named runs in that physical block contribute \(c_{r_u}(B_u)\). Conversely any such compatible run filling gives one distinct path, as the interblock arcs are uniform.

For parent adjacency A put X=diag(x_u), and \(W_T=1+\mathbf1^\mathsf{T}X(I-AX)^{-1}\mathbf1\) as a formal series. Its monomials count block walks with the correct order and length, including the empty walk. For q named possibly empty paths take \(W_T^q\); the coefficient of \(\mathbf x^{\mathbf r}\) multiplies \(\prod_u c_{r_u}(B_u)\). Summing gives \(P_q(T[B_u])\). This is a recursive compiler: compute child run menus, form the parent response, and feed it into the next lift. At a transitive fiber of size m, \(P_q=q^m\) and \(c_j=j!\,S(m,j)\). This provides an explicit interface for the entire polygonal carousel family. A single H value of each block does not suffice; retaining the run index is the analog of retaining phase when gluing signed trace polynomials.

Replay: node verify.cjs. The exact numerical theorem is the cutoff on constructible odd polygonal layers; the tournament theorems are the marked expansion, the rotation-versus-module distinction, and the run-interface formula. None asserts a new Fermat prime or a classification of all possible tournament H.

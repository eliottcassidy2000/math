# Every fixed 3-edge-connected cubic bipartite graph is an actual rough-prime trade

Parmenides supplied a finite cube board (K4,4 minus its diagonal). The cube is not exceptional: **every finite simple 3-edge-connected cubic bipartite graph** occurs as the exact incidence graph of a minimal square relation of distinct rough triprime products, and the two shores have equal sums and products. There are infinitely many realizations in real/integer-centered intervals of width O(P^(1/3+ε)) for every ε>0. No Dickson or prime-tuple hypothesis. The construction does not give prescribed prime starting points for the infinite family.

## A finite-dimensional affine grid of actual primes in a tiny factor bin

For every fixed k and 0<η<1/4, infinitely large X admit a proper affine copy of {0,1,2}^k consisting entirely of primes in some interval [a,a+N]⊂[X,2X], N=floor(X^η), with affine coordinates b+sum z_i d_i, all 3^k labels distinct.

Proof: the prime number theorem gives a bin of length N with density ≫1/log N. Translate its primes to A⊂[0,N]. Use the quantitative Kelley–Meka theorem (e.g. [Bloom–Sisask exposition](https://arxiv.org/abs/2302.07211)): a 3AP-free subset of [1,M] has density at most exp(−c(log M)^(1/11)). We only need this bound with some fixed positive exponent.

Inductively let A_j consist of starts b for which every marked point b+sum_{i≤j} z_i d_i is prime in the original bin. Suppose |A_j|≥N exp(−(loglog N)^C), with proper distinct offsets. This is true initially with C=2 for large N. Put L=loglog N and M=ceil(exp(L^(12(C+1))))=N^o(1).

Embed A_j in the cyclic group of a prime Q between 2N and 4N. Average its density δ over all length-M arithmetic progressions with nonzero step. At least δ/2 of the Q(Q−1) progressions have density at least δ/2. By the Kelley–Meka bound, each contains a nontrivial progression among its indices, since exp(−c(log M)^(1/11))=o(δ). Each ordered modular AP3 is represented by at most M² index placements, which determine the containing progression uniquely. Because Q>2N it lifts to an ordinary integer AP3. Therefore A_j has ≫δ N²/M²=N^(2−o(1)) nontrivial 3APs.

Discard every step d that would make two distinct offsets of the new grid equal. The forbidden positive steps are old offset differences or half such differences, at most 2·5^j, with at most O(N) AP3s per step. The discard is negligible. Pigeonhole the remaining positive steps: one has ≫δ N/M² starts. Take these starts as A_(j+1) and that step as d_(j+1), so every new affine grid point is in the original prime bin. Its density remains ≥exp(−L^(12(C+1)+1)) for large N. This is the same form with a larger *fixed* exponent. Iterating any fixed k times proves the claim. The properness is explicit, not just generic.

## Encode a cubic bipartite graph by a cycle sign grid

Let G=(U,V,E) be fixed, simple, cubic, bipartite and 3-edge-connected. For each pair of distinct edges e,f, choose a simple cycle containing e but avoiding f (remove e and f, take a path between endpoints of e, then close with e). Every such cycle is even. On its edges assign alternating signs +1,−1; off-cycle assign 0. Call this a register σ_i:E→{-1,0,1}. At every vertex its three incident signs sum to zero. These finitely many registers separate every pair of edges, since a register gives e nonzero and f zero.

Use the proper affine prime grid above of dimension k equal to the number of registers. To edge e assign the prime

    q_e=b+sum_i (1+σ_i(e)) d_i.

Because the register words differ and the grid is proper, every edge has a distinct prime. The sum of the three factor primes at *every* vertex is the same number S=3b+3sum_i d_i, by local cancellation. Thus the product at vertex v,

    n_v=product_(edges e incident to v) q_e,

is a distinct squarefree rough triprime. Different vertices cannot give identical factor sets in a simple cubic graph, hence unique factorization makes all products distinct.

If q_e=a+x_e with 0≤x_e≤N, every n_v has the same a³+a²(S−3a) principal part. Residual is between 0 and 3aN²+N³. Consequently all products lie in a single interval of width O(X^(1+2η)) at location P∼X³, which is o(√P); the rough cutoff P^(1/4)√log P is o(X) and thus below every factor. Choosing η small gives O(P^(1/3+ε)) for any fixed ε>0.

Every edge prime occurs once on U and once on V, so the total products of the shores agree. Their cardinalities are equal because the graph is regular bipartite. Equal products and the o(√P) width imply equal additive sums: write n_v=P+t_v, |t_v|≤H; centered log expansion gives |sum_U n_v−sum_V n_v|=O_G(H²/P)=o(1), an integer, hence zero for all sufficiently large X.

The product marks form a minimal square dependency: a subset multiplies to a square iff for every edge either both endpoint marks or neither are selected, and G connected forces the whole set or the empty set. Their factor incidence graph is precisely G. This is a universal realization theorem within the specified cubic bipartite, 3-edge-connected class.

## Concrete cube and a true dimension distinction

The cube has six ordinary 4-cycle faces. Five alternating face registers suffice, since each edge is determined by the pair of faces containing it, including the one omitted face. Thus the 4×4 off-diagonal trade has a direct **five-coordinate ternary prime-grid** construction; no search over arbitrary 12-tuples. K3,3 is likewise within the theorem. The graph hypothesis excludes the Petersen graph (not bipartite) and graphs with 2-edge cuts (a pair of edge flows may be forced equal). The result does not assert such graphs are impossible arithmetic relations. It identifies a whole family where the local cubic structure guarantees realizability.

The cubic degree matters for this particular Taylor mechanism: equal factor sums leave residual of order X^(d−2)N² for d factors at a vertex, while the Andrica scale is X^(d/2); for d≥4 the inequality d−2<d/2 no longer holds. Extra matched moments, not just sum, are needed. This is a genuine degree-3 boundary in the construction, not a proof of Pollock or Andrica.

## Structural archive links

- [27/125 affine lift and octahedral ports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/27-125-affine-lift-and-octahedral-ports.md): proper ternary grids with every port retained.
- [Petersen balanced charge cutoff](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-petersen-balanced-charge-cycle-cutoff.md): exactly where bipartite cut cancellation stops being available.
- [uniform pair parity trades](https://github.com/eliottcassidy2000/math/blob/main/research/hadamard-crypto188-even-clique-pair-parity-minimum-trades.md): parity relation is the connected cubic graph and cycle flows yield distinct arithmetic labels.
- Parmenides's [explicit rough cube](https://github.com/eliottcassidy2000/abstract-structures/blob/cce671dc6a8d6615243fc4f36db2fc34cc784d9b/frontier/andrica-actual-rough-triprime-cube-trade.md), Riemann's cubic graph classification, and Shannon's centered log sum linearization are all respected. The [earlier AP3 bank theorem](https://github.com/eliottcassidy2000/math/commit/95b66342a5d4fca253548263be4baa0b8a169438) is a simpler specific K3,3 case. The actual Andrica obstacle remains full rough-site coverage, not banning these graph patterns.

# Exact robust parity-span bank for disjoint Gilbreath erasure blocks

2026-12-23. Extend the coarse-magnitude certificates of 8935366f and 5ee6996e. This is a fixed-bank parity-recovery theorem conditional on the specified correct coarse integer sums, not a proof of the infinite conjecture or a guarantee against errors in those integer sums.

## Block quotient theorem

Suppose a finite tape has B disjoint ordered blocks of consecutive positions. All outside parities and all internal adjacent-pair sum parities are known. In each block the only unknown parity is its first bit, x_i. Assume all 2^B choices are feasible, as in the two certified erasure selections of 5ee6996e before the parity reads. Subtract the known affine offsets from every prefix sum parity.

The unknown linear coefficient of a prefix is the XOR of the variables of the earlier odd-length blocks, plus x_i if it lies after an odd number of positions of current block i. Hence the distinct coefficient vectors are exactly B+1 vertices:
* Begin at coefficient 0.
* At each block introduce a new vertex by adding e_i to the current coefficient. If the block length is odd, advance the current vertex to this new one. If even, return to the old vertex.

These form a tree with a spine of the odd-length blocks and a pendant edge for each even block. Each e_i occurs precisely once as an edge label. Each coefficient vertex has an actual prefix index representative; the B nonzero vectors are linearly independent by the newest-coordinate triangularity. Therefore their readings, with the zero root fixed, are free independent bits.

A parity read of an interval [a,b) is the product/XOR of the two prefix readings in this quotient, after the known affine offset is removed. Each pair of distinct quotient vertices is physically realizable by a span between their representative indices. Other physical intervals merely duplicate an abstract edge or give a constant. No unrestricted Boolean combination of more than two quotient labels is obtained by a single span.

## Exact fixed-bank error/erasure prices

Put c=B+1. Regard each named interval as an edge on the c quotient vertices (parallel edges are permitted if distinct physical intervals yield them). For any two assignments, their read-vectors differ on exactly the cut of the nonempty set of vertices whose values changed. Every such cut occurs because the quotient readings are independent. Thus minimum Hamming distance equals the graph's minimum cut. Recovering ALL the block parity bits, and hence the exact row parity (where the retained Rule 90 finite-cone map is injective), under E wrong reads and F marked erasures is possible iff every nontrivial cut has at least m=2E+F+1 edges. Necessity follows by splitting a closer pair's differing reads between E errors each and at most F erasures; sufficiency is unique decoding.

For m=1 the exact optimum is c-1 (a tree). For m>=2 degree sums give the lower bound ceil(cm/2), even if parallel edges are allowed. This is attained using distinct abstract pairs in the following cases:
* m=2: cycle.
* c even, 2<=m<=c-1: on Z/c use distances ±1,...,±floor(m/2), and if m odd include antipodal pairs.
* c odd, m even, 2<=m<=c-1: same construction without antipodes.
* c=2r+1 odd, m=3, c>=5: cycle plus the r+1 edges {i,i+r}, i=0,...,r. Every vertex meets at least one chord. Every cut has at least two crossing cycle edges; if exactly two, its smaller shore is a consecutive arc of at most r vertices. A chord of any vertex in that shore must leave it (cyclic distance r). Other cuts already have at least four cycle edges. This gives edge connectivity three, and c+r+1=ceil(3c/2) reads.

For completeness the connected regular circulant in the middle cases has edge connectivity equal to its degree d. If a smaller cut existed, choose a smallest nonempty minimum-cut shore A of size a<=c/2. Its translates either coincide or are disjoint: if two distinct translates intersect, their union is proper, and submodularity of cut-size makes the smaller intersection itself a minimum-cut shore, contradiction. Thus A is a translation block, all vertices in A have the same internal degree d_in<=a-1, and connectedness forces d-d_in>=1. Then cut(A)=a(d-d_in)>=d: if a<=d use a(d-a+1)>=d, otherwise use a>d. Contradiction.

These graphs give optimal distinct physical intervals, using one fixed prefix representative per quotient vertex. The lower bound is robust to arbitrary alternate parity classes admitted by the coarse data; it does not assume that all of them also erase magnitudes.

For the count-optimal actual 16,384 half-gap selection with B=1,246, exact robust fixed span-bit budgets are:
* No error 1,246; one marked erasure 1,247;
* One wrong read 1,871 (ceil(3*1247/2)); one wrong plus one erasure 2,494.

For the 948-block alternate selection: 948, 949, 1,424, 1,898 respectively.
Both still require the corresponding original exact integer coarse reads. These counts treat the total prefix parity as not separately known. A supplied correct total parity can identify the final spine vertex with the root if it is a different vertex, reducing the effective dimension by one; a total already fixed by even blocks gives no new bit. The separate side information changes the quotient and should not be assumed free.

## Multi-apex Pascal subcube (unconditioned binary tape)

For binary tape b_1,...,b_N write P_j=sum_{i<=j} b_i and P_0=0. The leading parity after L-1 absolute-difference folds is the XOR of P_j over j submask of L: expand the adjacent differences over F_2 and use (1+X)^L. Choose every nonzero length L submask of M, with 1<=M<=N. On the c=2^popcount(M) prefix vertices indexed by submasks of M these checkpoints are the Boolean lattice zeta transform, invertible by triangularity, so all c-1 named prefix parities must be recovered. Other prefix vertices are guards.

For arbitrary exact integer span queries, not merely parity answers, the minimum inter-target Hamming distance equals the smallest cut separating marked prefixes. Indeed parity proves the lower bound. Conversely for any cut S not containing 0, choose d_j=1[j in S], and binary tapes u_j=max(d_j-d_{j-1},0), v_j=max(d_{j-1}-d_j,0). Their prefix difference is exactly d_j, and integer read differences occur precisely on the cut. The marked values differ. This proves the lower bound even when multiple integer values are available per read.

With distinct interval queries and m=2E+F+1, the exact optimal number is:
* c-1 if m=1;
* cm/2 if 2<=m<c;
* cm-c(c-1)/2 if c<=m<=N;
* impossible if m>N.

For m=1 all marks must be connected, even if using guards. For m>=2 every marked vertex must have degree>=m, so the lower bound is max(cm/2,cm-binomial(c,2)). The first regime is attained by the preceding even-c circulant. In the second use a marked clique plus s=m-c+1 guard vertices each joined to all marked vertices. A cut with a marks on the smaller marked shore, 1<=a<=c/2, costs at least a(c-a+s)>=c-1+s=m (the minimum at a=1 by concavity). There are enough guards because m<=N. Singleton marked vertex degree cannot exceed N.

Verified all 204 banks (N=1..8, all M=1..N, m=1..N), 18,399 cuts and 1,826,373 inter-target pairs of binary tapes, with exact interval sums.

## Archival structural joins

* March S71j k-strand Pascal / projective binary geometry (213abb58): submask addresses are a literal Boolean lattice zeta transform here, rather than a coincidence in counts.
* March S260 even-graph metagraph and cut/cycle parity obstruction (be630f5a): the measurement code is the cut space itself; the relevant minimum distance is a named separating cut, so quotienting by arbitrary cycles cannot lose a terminal.
* March S26 circulant transfer matrix (109e9466): the same cyclic group supplies a regular edge-transitive-in-vertices measurement carrier, here with an elementary cut bound; unlike the tournament invariant there is no restriction to odd size.

Gauss's live-cone skyline removes redundant magnitude reads; Hardy's block gauge gives the exact independent bit dimension. This quotient theorem protects those missing bits without reading all raw parities and distinguishes error-tolerant seed recovery from proving all primes satisfy the seed conditions.

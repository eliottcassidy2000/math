# 000138 — graph-marked line arrangements: exact dense multiplicity tariffs

Cycle 179/223. Pinned [README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000138-permuted-codes-conjecture-false/README.md) contains the elementary plane-curve principle that a low-degree polynomial with too many distinct roots on a line contains the line. Here we study ordinary projective line arrangements with graph-marked crossing points. No code recognition, watermark detection, disguised-code test, application to a cryptographic system, or extension of that source's algorithms; other sections not reviewed.

Let L_1,...,L_n be distinct projective lines over a field with no triple concurrence, and G a simple graph on n vertices. Mark the crossings L_i∩L_j for edges ij∈G. Let α_m be the least degree of a nonzero homogeneous polynomial vanishing to order at least m at every marked point; α_0=0. Write δ=min degree(G) and F=∏L_i. A single forcing step is exact: if polynomial degree D<m deg(i), its restriction to L_i has m roots counted with multiplicities at each of deg(i) distinct points and must vanish identically. So L_i divides the polynomial. If all n lines are forced, division by F subtracts two from the required multiplicity at every marked crossing (two distinct line factors meet and no third).

## Dense-graph theorem and parity split

For every graph and every m, one has
```
 α_m ≥ m min(δ,n/2).
```
For m=1, D<min(δ,n/2) forces all lines, contradiction. For m≥2, D<m min(δ,n/2) forces all lines, and after division D−n<(m−2)min(δ,n/2), contradiction by induction. This argument includes D<n (already impossible).

If δ≥n/2, the even steps have exact value α_(2k)=kn, achieved by F^k. For δ>n/2, every extremal polynomial of degree kn is a scalar multiple of F^k, since strict root forcing applies at every stage down to zero. This is a genuine rigidity-versus-capacity distinction at n/2.

For odd multiplicities write α_(2k+1)=kn+c_k. Multiplying by F gives c_k≤c_(k−1) and the lower bound gives c_k≥ceil(n/2). If δ>n/2 and k(2δ−n)≥α_1−δ, then α_(2k+1)=n+α_(2k−1): the candidate upper kn+α_1 is at most (2k+1)δ, so every polynomial of degree below the claimed equality would have all n lines forced and contradict minimality at m−2. Thus the odd intercept stabilizes permanently by k≥max(1,ceil((α_1−δ)/(2δ−n))). Since α_1≤n−1, this is a finite uniform bound in terms of n,δ.

If G has an independent set of size n−δ, the complementary δ line factors give α_1=δ; when δ≥n/2 the recurrence then holds for every odd step and α_(2k+1)=kn+δ. Examples:
- K_n, n≥3: α_(2k)=kn, α_(2k+1)=kn+n−1.
- K_n minus any nonempty matching, n≥4: α_(2k)=kn, α_(2k+1)=kn+n−2.

For K_n the odd minimum space has dimension n: at m=1 the polynomials ∏_{j≠i} L_j are independent (restrict to L_i). Every degree n−1 polynomial through the crossings restricts to a scalar multiple of that corresponding product on each line, so subtract these n polynomials, then the residual divisible by F has degree less than n and must be zero. At higher odd levels strict forcing (k≥1) proves the entire minimum space is F^k times this base space. The even space is one-dimensional.

## K_(a,b): complete bipartite border, exact family of all minimizers

Let a≤b. The product of the a lines of the smaller shore, G_A, to power m gives degree ma. Conversely any polynomial below ma is forced to contain every smaller-shore line (each has b marked intersections and mb≥ma), and division by G_A reduces m by one. Hence α_m=ma. If a<b the same strict forcing applies at degree ma itself; the minimum polynomial is unique up to scalar.

For a=b=r, let G_B be the product of the other shore. Every degree mr minimum polynomial is a linear combination of the m+1 products
```
 G_A^j G_B^(m−j), j=0,...,m.
```
Proof: restriction to each A-line is a scalar multiple of G_B^m, since the degree mr is exhausted by its r prescribed roots of order m. At any crossing of two A-lines, G_B is nonzero (no triple concurrence), so their scalars agree. Subtract that common multiple of G_B^m, divide by G_A, and induct. For r=1 there is only one scalar, so the proof still holds. Independence follows by restricting successively to one A-line and dividing, or from nonconstant G_A/G_B. Thus balanced bipartite K_(r,r) has exact minimum-space dimension m+1 despite its exact growth α_m=mr.

This makes the user's K5 versus K3,3 comparison especially literal. K5 has degree sequences 4,5,9,10,..., minimum-space dimensions 5,1,5,1,...; K3,3 has 3,6,9,12,... with dimensions 2,3,4,5,... . Both have exact odd/even growth structure but it is different: strict dense clique forcing leaves a parity-rigid residue, balanced bipartite complete intersection retains a growing pencil of cross-ratios. None of this asserts those graphs are topological duals in general embedding.

Exact replay over F101 using lines y=i x+i² (i=0,...,n−1), crossings x=−(i+j), y=−ij, monomial basis of affine degree≤D (homogenize with z), all Hasse derivative conditions of total order<m. For m=1..4, K5, K3,3, K6 minus perfect matching, and K2,3: degree one below each stated minimum has nullity zero. At the minima the respective dimensions were (5,1,5,1), (2,3,4,5), (3,1,3,1), (1,1,1,1). The matching-removed odd dimension 3 is a finite observation, not generalized here.

## Archive crosswalk

- [July THM-742 arrangement-driven vertex drift](https://github.com/eliottcassidy2000/math/commit/97f7fb63b999a5cd5005699ff9879ece7eede39f): boundary incidences can lower a quantitative term that raw perimeter misses. Here marked crossing incidence supplies an exact multiplicity threshold not captured by the number of lines alone.
- [Gilbreath fixed-translation affine singular-series arrangement](https://github.com/eliottcassidy2000/math/commit/45725f6cd1d38cdb5c58c6128ffff9ab9ca49e10): which pairs of zero lines coincide matters to CRT mean geometry. Our no-triple-concurrence condition ensures crossings remain distinct; a reduction modulo primes that creates collisions requires a new degree tariff, not this one unchanged.
- [Moore six-star pooled-switch obstruction](https://github.com/eliottcassidy2000/math/commit/0e4c8f0a5a6096cfb345679529d28ded62644b19): the K6 vertex-star incidence may hide a pooled binary cancellation while real directions stay distinct. Here vertex stars force line divisibility with the same named incidences, but multiplicity and field characteristic enter differently.
- Peer [polynomial Keller line-arrangement boundary extension](https://github.com/eliottcassidy2000/math/commit/e9aadf296a23e7f2de9cca188221556e9fc22f39) distinguishes matching crossing profiles from genuine extension. Our minimum polynomial spaces give an exact size/capacity ledger before any boundary-profile gluing. The current integral five-card fixed-deck and Hurwitz stabilizer results likewise warn that multiple compatible local charts need not specify one global object.

The underlying result is classical plane interpolation applied to a marked graph. No attack, code recognition procedure, or conjecture proof beyond the scoped line-arrangement theorem.

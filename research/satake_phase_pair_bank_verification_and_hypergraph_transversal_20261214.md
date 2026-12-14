# Choosing pair-phase repairs encodes vertex cover, but verifying them needs no factorization

Start from the [prime-depth criterion](https://github.com/eliottcassidy2000/math/commit/8204d92cd260d75928f031fc82a3a774abaa8723) for a phase star and [Euler's private-prime construction](https://github.com/eliottcassidy2000/abstract-structures/commit/37716aaf0e8123b4c1e19e80595eb2f3aff567e5). The input gives an anchor a and distinct nonanchor indices j on visible trace support; write d_j=a/gcd(a,j). After the full star, the additional primitive pair reads are edges of a graph. At p^h they work exactly when the induced graph on the d_j divisible by p^h is connected. All claims are for the torus of phase equations, before imposing Satake root conditions.

## Factorization-free verification

Give an edge ij its modulus g_ij=gcd(d_i,d_j). For two sites i,j let R_ij be the least common multiple, over paths from i to j, of the greatest common divisor of the edge moduli along each path (take 1 if there is no path). Then the bank is valid iff R_ij=gcd(d_i,d_j) for every distinct pair. Indeed a prime-power divides R_ij iff at least one path has all its moduli divisible by that prime-power, equivalently a path exists in the corresponding induced graph. The target divisibility cannot be exceeded because it holds on every such path.

Compute the matrix without enumerating paths or factoring: initialize R_ij to the read-edge modulus or 1, and R_ii to d_i. Use ordinary Floyd–Warshall intermediate-vertex order, replacing sum by lcm and multiplication by gcd. For each k the update is R_ij←lcm(R_ij,gcd(R_ik,R_kj)). On each prime valuation this is exactly the widest-path update (max/min); the calculation itself requires only gcd and lcm of divisors of a. It uses O(|I|³) arithmetic operations with polynomial bit complexity in the binary input. This is a direct verification algorithm, not a way to find an optimal smaller bank.

## Exact hypergraph reduction

Let F be a finite hypergraph on V with nonempty hyperedges. Add one auxiliary site h. For each hyperedge S choose a spanning tree on S (empty for a singleton), and let E₀ be the union of their edges. Assign a different prime to each of the following instructions:
- active set {x,y} for each xy in E₀;
- active set {h}∪S for each hyperedge S;
- active singleton {v} for each site, including h.

Let a be the product of those primes, d_v the product of primes whose active set contains v, and j_v=a/d_v. The singleton primes make all the indices distinct, all j_v are smaller than a, and gcd(a,j_v)=j_v. Thus these are actual phase-equation weights with squarefree anchor, and verifying the upper bound never depends on multiple prime-power levels.

The first type forces every edge of E₀. In the second type S is then already connected, so it needs exactly one selected edge from h into S. Singleton prime instructions impose no edges. All pairs not in E₀ or not incident to h can be dropped: they are not needed to connect S and cannot attach h. Therefore the exact smallest number of extra pair reads is
  |E₀| + τ(F),
where τ(F) is the minimum number of vertices meeting every hyperedge. This extends verbatim to nonnegative site costs on edges from h (replace τ by the weighted transversal cost, and add the cost of E₀).

For hyperedges of size two this becomes |E(G)| + τ(G) for ordinary [Vertex Cover, called Node Cover in Karp's original paper](https://cgi.di.uoa.gr/~sgk/teaching/grad/handouts/karp.pdf). The decision version is NP-complete even for squarefree anchors with no active layer larger than three sites. A certificate is the edge set and the gcd/lcm verification above is polynomial. The reduction uses the first O(|E|+|V|) primes obtainable by sieving a polynomial range; the output weights have polynomial bit length. Meanwhile that same restricted family with at least one edge needs exactly **two** unrestricted invariant mixed reads after the star: each triple-layer prime contributes a rank-two elementary abelian group, each pair contributes rank one, and independent primes combine by CRT. Picking the pair reads is therefore computationally harder than verifying a supplied bank or pricing unrestricted mixed reads in this family. This is a static optimization result, not a separation of complexity classes.

Archive draws: [Erdős #40 via Sidon-cleaning vertex covers](https://github.com/eliottcassidy2000/math/commit/40a70f6dfe2a9e8e396e1791061007e379c378ee) suggests making a global cover constraint visible at separate local ports; [staggered prism matching blockers](https://github.com/eliottcassidy2000/math/commit/d69ee74464bb56ad27fc1bfc6a115d3a64631e1a) cautions against certifying only a preferred family of routes; [the pinned planar relative Smith module](https://github.com/eliottcassidy2000/math/commit/b04687d7d81b8da8559cb0ad9dd13c657cf71607) suggests retaining the full modulus of every connection rather than its lowest nonzero digit. The gcd/lcm closure is the corresponding comparison mechanism in the phase star.

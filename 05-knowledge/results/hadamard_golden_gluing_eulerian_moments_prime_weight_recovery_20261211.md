# Golden cut moments recover the individual prime-power weights

The [marked golden gluing count](https://github.com/eliottcassidy2000/math/blob/408a541f989932adf0f9c56087e5571ad7c7d55a/05-knowledge/results/hadamard_golden_marked_gluing_primitive_ideal_zeta_20261211.md) allows two choices of root at every split prime power. A joint moment computes exactly what remains after the root names have been forgotten. There is no limiting or prime-distribution assumption in the first theorem.

Fix an admissible level d>1 coprime to 5. Sample k phases u_i independently uniformly from its admissible roots. Put

    w_p = log(p^v_p(d))/log d,
    S_ij = 2 log gcd(d,u_i−u_j)/log d − 1.

For split p the two roots are distinct mod p. Thus agreement retains the full p-power and disagreement loses the full p-power. Label either root + at each prime; write ε_ip for the independent uniform sign. Then S_ij=Σ_p w_p ε_ip ε_jp. The choice of which root is named plus vanishes from all comparisons.

## Exact Eulerian rule

For a finite loopless multigraph G on the phase labels (edge occurrences are distinguished), expand the product ∏_(ij∈E(G)) S_ij. Assign each edge occurrence a prime p dividing d, with its factor w_p. Its expectation is zero unless the edges assigned to every individual prime form an Eulerian multigraph (every degree even), and is exactly the product of the chosen weights otherwise. Thus the expected product is a finite sum over prime-colored Eulerian partitions.

Proof: for each label i and prime p, the corresponding sign appears with exponent the degree at i in the p-colored subgraph. The independence and sign symmetry make odd exponents vanish and even exponents equal one. In particular the moment is strictly positive if and only if G itself is Eulerian, since assigning all edges the same prime witnesses positivity. Two distinct comparison edges are uncorrelated, whether or not they touch. Yet every simple cycle has nonzero joint moment, and for a single simple cycle of length ℓ the moment equals Σ_p w_p^ℓ: no proper nonempty edge subset of that cycle is Eulerian. The length-two doubled edge gives the same power-sum rule for ℓ=2.

Consequently the joint readings reconstruct the prime-power weight multiset exactly. If d has at most q prime factors, use cycle moments ℓ=2,…,q, plus the known first moment of the weight multiset Σw_p=1. Newton's identities give the monic polynomial with those weights as roots, padding with zeros if necessary and deleting the zero roots after recovery. If d is also given, d^(w_p) recovers each prime-power size. This is recovery from exact ensemble moments, not a practical factoring claim. If the ramified prime is included, its one allowed local phase is deterministic; subtract its known contribution w_5 from S before applying the same law.

## Simplex arrangement law gives all limiting mixed moments

Use the cut-bin Dirichlet(1,…,1) limit for sampling ordered k-tuples across levels from the seminar's arrangement law. There are M=2^(k−1) cut signs; each comparison character χ_ij sends the cut to +1 or −1 according as its endpoints agree or differ. For comparison edges e_1,…,e_l, the limiting moment is

    (1/(M)_l) · Σ_(σ∈S_l) M^(#cycles of σ)
         · ∏_(cycle C of σ) 1[edge occurrences in C form an Eulerian graph],

where (M)_l=M(M+1)⋯(M+l−1). To derive it, integrate the product of linear forms in uniform simplex weights. A tuple of bins with multiplicities n_b contributes ∏ n_b!/(M)_l. Count the factorials as permutations preserving each tuple's bin choices. A cycle of the permutation therefore requires one common bin; summing the product of its characters over the cut group gives M if the edge set is Eulerian and zero otherwise. For a single simple ℓ-cycle, only one-cycle permutations contribute, giving (ℓ−1)!/[(M+1)⋯(M+ℓ−1)]. At k=ℓ=3 this is 1/15; at k=ℓ=4 it is 1/165.

The exact fixed-level rule and the averaged arrangement law are complementary: the first recovers the underlying prime weights, the second describes what their mixture does. Pair covariances cannot even distinguish a path from the edges of a cycle carrying a positive joint read. The positive parity test is about this comparison model, not the oddness of the number of tournament Hamiltonian paths.

Replay: `03-artifacts/scripts/hadamard_golden_gluing_eulerian_moments_replay_20261211.js` tests all sign assignments for an edge, a path, cycles, and two cycles meeting in one vertex.

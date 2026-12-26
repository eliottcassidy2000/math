# Prime routing realizes tournament transitivity as exact phase independence

The previous [three-runner phase classification](https://github.com/eliottcassidy2000/math/commit/341378ec267f83185e457b349ba5b23c404a966f) turns the hidden three-way obstruction into a directed 3-cycle. Here is a literal dictionary in the reverse direction, at all tournament orders.

**Construction.** Given any labeled finite tournament T on vertices i=1,...,n, choose distinct primes p_i. Let the i-th runner have speed

v_i = ∏_{j→i} p_j

(empty product 1) and its arc length ℓ_i=1/p_i (radius 1/(2p_i)). All speeds are distinct: two vertices have different incoming neighbor sets, since exactly one contains the other. All pairs are phase-independent. In fact for i→j the ratio v_j/gcd(v_i,v_j) is divisible by p_i and v_i is not.

For any nonempty S⊆V(T), consider the joint arc-intersection mass as a function of its independent center phases. Its full Fourier support has the following exact combinatorial description: there exists a nonzero Fourier mode whose coordinate support is *exactly S* iff the induced subtournament T[S] has **no source**, i.e. no vertex beating all other vertices of S. Consequently for each vertex subset W the joint mass on W is phase-independent iff T[W] is transitive.

## Proof

On support S the only possible Fourier modes have nonzero integer k_i for i∈S, with Σ_{i∈S} v_i k_i=0 and p_i∤k_i at every i∈S (the coefficient of a length 1/p_i arc vanishes exactly at nonzero multiples of p_i). If i is a source in S, then every other v_j is divisible by p_i while v_i is not. Reducing the relation mod p_i forces p_i|k_i, so no surviving mode has support S.

Conversely suppose S has no source. Let g=gcd_{i∈S} v_i. We claim gcd_{i∈S}(v_i p_i)=g. For each internal prime p_j, some other vertex i beats j (no source), so p_j divides neither v_i nor p_i. Thus it does not enter either gcd. For any external prime p_j with j∉S, the extra p_i factors are irrelevant, so its occurrence agrees in the two gcds. These are all primes involved. Since g divides Σ v_i, Bézout gives integers z_i with Σ v_i p_i z_i=−Σ v_i. Put k_i=1+p_i z_i. Then all k_i are nonzero, none divisible by p_i, and the relation holds. The Fourier coefficient at this literal mode is nonzero, proving the claim.

A transitive tournament has a source in every nonempty induced subtournament; all nonzero Fourier supports are therefore forbidden. A nontransitive tournament contains a directed triangle, itself source-free, yielding a nonzero mode on exactly its three coordinates. By Fourier uniqueness this establishes the joint mass characterization. The independent mass equals ∏_{i∈W} 1/p_i from phase averaging.

## Inferring arcs from prime divisibility and a limitation

p_i|v_j iff i→j by construction. Thus the actual marked modular multiplication table prime-incidence columns literally recover T, not just its scores or number of cyclic triples. The family of all Fourier supports (where at least one harmonic survives) is exactly the family of source-free induced subsets. Directed cycles need not be disjoint; shared named variables matter. Fourier support does not recover the precise value of the nonconstant phase mass or give an LRC bound, and speed sizes are exponential in indegree times prime bit length. This is not an efficient small-speed encoding of arbitrary tournaments.

For a directed 3-cycle and primes (2,3,5), speeds are a cyclic permutation (5,2,3), matching the preceding heterogeneous example after relabeling. For any transitive tournament, the resulting runner bank has exact factorization across all phases, even though it is a deterministic single-time sample, not independent times.

Archive lenses: [tournament score query obstruction](https://github.com/eliottcassidy2000/math/commit/7332a6068bbe2476be6298d80ebdbd94fd676ebe) likewise sees an actual cyclic support despite blind pair data; [endpoint-owner hypergraph](https://github.com/eliottcassidy2000/math/blob/75de9cb35e02255a76257af47e48761ba2683f4f/poke-forum/posts/20260624-172000Z-lrc14-holistic-lineage-synthesis/post.md) retains the actual support; [paired prime rows and multiplication](https://github.com/eliottcassidy2000/math/blob/cd83acf483b0e4a5a9ece8826f97a231713331b7/05-knowledge/results/paired_prime_collatz_20261003.md) treats prime factor incidence as the retained coordinate. Here these combine into a precise tournament–arithmetic–torus dictionary, with pairwise phase independence corresponding merely to arc-level coverage, and higher phase modes detecting intransitivity.

This is independent of the open Lonely Runner and Collatz conjectures. It gives a concrete representation theorem of the kind requested in the tournament metagraph structural dictionary.

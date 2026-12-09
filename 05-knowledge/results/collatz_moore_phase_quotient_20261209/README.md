# Collatz returns as tournament matchings, and a no-compression theorem for Moore branches

2026-12-09. Sources in the repo: [Collatz prime-power packet sieve](../collatz_stopping_zsigmondy_cycle_sieve_20261209/README.md), [rooted Moore transport and primitive tournament frequencies](../primitive_tournament_moore_holonomy_20261208/README.md), [Hoffman–Singleton two-coordinate transport](../moore_50_two_dimensional_transport_20261208/README.md), and [Hamiltonian-path-filtered Moore counts](../moore_class_paths_and_odd_spectra_20261203/PATHS.md). The two implications below concern contact matchings, not ordinary tournament Hamiltonian-path totals or unrestricted Collatz convergence. For background on the graph side see [Hoffman–Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf).

## 1. Mixed Collatz packets as marked tournament circuits

Reduce a packet affine map g_i(z)=a_i z+b_i modulo 49, using inverses of powers of 2. Follow a closed mod-7 itinerary of length r. Choose integer representatives r_i from 0 to 6, and write a lift as z_i=r_i+7t_i. The true next sheet is
\[
t_{i+1}=\bar a_i t_i+\beta_i,\qquad
\beta_i=(a_i r_i+b_i-r_{i+1})/7 \pmod 7 .
\]
Use any denominator prime to 7 to interpret the quotient, or work in the localized ring. This is exact and allows mixed odd runs and even gaps. If the product of the coarse slopes is 1, put S_i=∏_{j<i}\bar a_j and rescale each sheet by t_i/S_i. Since S_r=S_0=1, each step is now a translation with shift h_i=β_i/S_{i+1}. The fixed-point condition is exactly Σh_i=0. One cannot generally discard the partial products in this sum. If the product is not 1, the coarse fixed residue has exactly one fixed lift mod 49, so that rail cannot obstruct the return at this modulus.

Construct a real tournament on r sets of seven vertices, for r≥3 odd. Pad the chart by identity steps if necessary; the one-period return is unchanged. On each set use the Paley7 orientation x→x+q for q in {1,2,4}. Between cyclically successive sets orient exactly the perfect matching x→x+h_i forward and every other edge backward. Orient nonconsecutive set pairs uniformly in any direction. Thus the marked forward contacts are genuine tournament arcs. Their graph is a permutation cover of the cyclic schedule:
* Σh_i=0: seven directed r-cycles and seven one-period cyclic transversals.
* Σh_i≠0: one directed Hamilton cycle of length 7r consisting of contacts, and no one-period cyclic transversal.

Proof: each time around adds Σh_i in F7; the number of lifted cycles is the number of orbits of this translation. With directions forgotten, the contact graph in the second case is the odd cycle C_(7r), a degree-two Moore graph. This is an equivalence for the marked construction, not a claim about all paths or cycles in the rest of the tournament. Conversely any translation-marked cover of this form is read by the single congruence for the sum. In the synchronized mod-49 Collatz example every rail has displacement 2B when B≡2A mod 7; the nonzero translation and the connected Moore cover are literally the same test. Higher-level synchronized results work on the last seven lifts above any chosen lower residue.

## 2. A 21-vertex board where ordinary triangles miss the obstruction

For a three-step chart absorb shifts into labels within the copies of Paley7, leaving (0,0,δ). Every vertex has outdegree 3+1+6=10. Therefore the directed triangle count is C(21,3)−21·C(10,2)=385, independent of δ. More specifically, the count on transversals using only marked forward arcs is 7 when δ=0 and 0 otherwise; the all-backward count changes by exactly the opposite amount. The conclusion cannot be read from the score sequence or total directed-triangle count.

The ordinary directed **four-cycle** count does see the omitted information. Let ω=e^(2πi/7). On character k≠0 in each set the adjacency matrix is λ_k I+U−U^(-1), with λ_k=Σ_{q∈{1,2,4}}ω^(kq), and U the forward matching on the three sets. The backward nonmatching adjacency is minus the inverse on that character because the all-ones block vanishes. Then U³=ω^(kδ)I. The trace of (U−U^(-1))² is −6, of its cube is 3(ω^(kδ)−ω^(-kδ)), of its fourth power is 18, and its trace is 0. The constant-character summand is independent of δ. Hence the difference in fourth traces from δ=0 is
\[
12\sum_{k=1}^6\lambda_k(\omega^{k\delta}-\omega^{-k\delta})
=84\bigl(1_{-\delta\in\{1,2,4\}}-1_{\delta\in\{1,2,4\}}\bigr).
\]
All closed walks of length four in a tournament are directed four-cycles with four distinguished starts (no loops or 2-cycles). Thus the counts are 2772 at zero, 2751 at a nonzero square, 2793 at a nonsquare. The base value follows by powering the constant-character 3×3 block (diagonal 3, forward entry 1, backward 6), adding the six nonconstant blocks at δ=0, then dividing by four; the replay counts all seven boards directly. This is a concrete pair of successive readers: connected Moore geometry detects zero versus nonzero, and the fourth moment recovers the quadratic sign which the contact geometry forgets.

## 3. The reverse implication: higher-degree Moore geometry prevents compression

Root a diameter-two Moore graph of degree d at v. Every neighbor identifies a branch with d−1 leaves; any pair of branches is connected by a perfect matching P_ij. The rooted Moore equation says
\[
P_{ij}+\sum_{k\ne i,j}P_{ik}P_{kj}=J_{d-1}\quad(i\ne j).
\]
Equivalently, direct contact and all two-step contacts exhaust the targets once. This gives transitivity of the induced closed-walk permutations on each leaf set: choose another branch j, reach any desired endpoint there in one or two steps, then follow the return matching.

Suppose there were a common coarse phase chart with m nonempty phase classes on each leaf set, and each matching sent whole classes bijectively to classes. Do not assume translations, a global deck automorphism, or equal sizes. Transitivity just proved forces equal class sizes: closed walks carry the phase of any specified start to that of any specified endpoint, and all these walks are bijections. Thus m divides d−1.

Functions constant on each phase class, with sum zero on each branch and zero at the root and branch centers, give an invariant adjacency subspace of dimension N=d(m−1). Each off-diagonal matching permutes classes; the vanishing branch sums ensure the graph adjacency sends no signal to the centers. The diagonal blocks on this subspace are zero because a leaf branch is independent. Thus trace is zero. The Moore equation on the subspace is A²+A=(d−1)I:
* d=7: the eigenvalues 2 and −3 require 5a=3N for the positive multiplicity a.
* d=57: eigenvalues 7 and −8 require 15a=8N.

Either way 5|N, or m≡1 mod 5. The only divisors of 6 or 56 passing this test are respectively {1,6} and {1,56}. Therefore **neither Hoffman–Singleton nor a hypothetical degree-57 Moore graph has a nontrivial proper common phase quotient of its rooted leaf matchings**, even with arbitrary phase permutations and arbitrary nonlinear fibre motions. The prior no-deck-symmetry result rejected one kind of global synchronized automorphism; the new quotient test does not require any such automorphism. For degree 57 the obvious seven-phase/eight-sites-per-phase candidate fails despite its correct arithmetic size.

A direct rooted triangle of actual Moore matchings can have no fixed point either: a fixed point would be a graph triangle. This is a local analogue of nonzero return translation, but the spectral calculation explains precisely why Collatz's *compressed* translation model cannot account for all Moore contacts. A theorem about graph existence or universal Collatz convergence would need to handle the uncompressed permutation system; the present work does not claim either one.

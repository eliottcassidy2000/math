# Programmable prefix profiles for unactivated congruence unions

2026-12-11. The unactivated version of [Erdős #25](https://www.erdosproblems.com/25) has more freedom than just the interval of exact natural densities. For a fixed infinite family of distinct moduli let h₀ be its centered Haar union. For any
h₀ < a ≤ c ≤ d ≤ b ≤ 1,
there is a single unactivated residue assignment with lower and upper natural densities (a,b) and lower and upper logarithmic densities (c,d). At the lower endpoint a=h₀ this also holds for pairwise coprime families, but not in general. No such profile programming is asserted for the actual activated problem.

## 1. Arbitrary mean targets, not just constant means

Let a>h₀ and prescribe any sequence p_i in [a,1]. Set G(N)=Σ_(i≤N)p_i. We can choose one assignment with prefix count C(N) satisfying
G(N)−1 ≤ C(N) = G(N)+o(N).

Use the sparse reserve from the unactivated constant-density construction. Choose a distinct reserve modulus m_i>2i for each i, with 2Σ 1/m_i<a−h₀. All nonreserve moduli form the centered base, then receive one Haar-typical profinite translation. Its integer union B has density β≤h₀, and has a density after adjoining every finite periodic union. Indeed, for each such union Q, rewrite B∪Q as a translate of B₀∪(Q−s), with only finitely many possibilities for Q−s given Q's period. For the countably many resulting Haar sets, ergodicity of addition by one gives a single typical translation. Compare the [profinite rotation lemma](hadamard_erdos25_one_profinite_translation_pointwise_density_20261211.md), which gives an exact minimum with a prefix ceiling but is not needed to make this particular translation typical.

At stage i, all hits before i are already final. If i is not yet covered and C(i−1)<G(i), give m_i the residue i. Otherwise give it residue m_i−1. Its only possible hit at or before i is the new designated hit at i. Define the forced set F after all assignments as B, every dummy progression, and the repetitions of the designated classes after their first hit. Every reserve forced progression starts at or above m_i/2, so a forced tail contributes at most 2NΣ_tail 1/m_i in [1,N]. A finite reserve piece differs from a periodic union in at most finitely many points. Thus F has a natural density f≤β+2Σ 1/m_i<a for **every** result of the greedy procedure.

The lower bound follows inductively: below target the next point is covered, while G increases by at most one. For the upper bound let k≤N be the last prefix with C(k)≤G(k)+1 (k=0 is allowed). A newly designated hit at any later stage would itself put the count at most one above target, a contradiction. Hence all further hits are forced, and writing F(N)=fN+E(N) gives
C(N)−G(N) ≤ 1+(f−a)(N−k)+E(N)−E(k).
Since E(N)=o(N), its maximum absolute value over k≤N is also o(N), proving the assertion. The same proof works when f=a.

Partial summation now gives Σ_(i≤N)1_(i hit)/i = Σ_(i≤N)p_i/i + o(log N). Thus one design programs both the Cesàro and logarithmic averages of a reference sequence, using exactly the same residue assignment.

## 2. Natural and logarithmic endpoints can be set independently within their necessary nesting

To attain (a,b) and (c,d), begin with a reference sequence taking values c and d on alternating logarithmically long blocks. For example use endpoints exp(L_j) with L_j=2^(2^j). Each final block dominates the harmonic mass of its predecessors, so the logarithmic lower/upper endpoints are c,d. For c=d the reference is constant.

Now overwrite sparse bursts starting at T_j=ceil(exp(j⁴)), ending at floor(exp(j)T_j), using a on alternate bursts and b on the rest. They are disjoint eventually. Their total harmonic mass up to T_j is O(j²), negligible compared with log T_j of order j⁴, and the same bound works at intermediate cutoffs. They therefore do not change logarithmic endpoints. Each burst has an ending index whose ratio to its starting index tends to infinity, so at those endpoints the ordinary prefix average tends to the chosen burst value. The reference sequence is everywhere between a,b, giving precisely the natural endpoints. The transfer in §1 preserves all four endpoints. In particular one can have an exact logarithmic density at *any* value between specified unequal natural endpoints.

The nesting is necessary for every set of integers, since logarithmic averaging is a weighted average of ordinary prefix densities up to an asymptotically negligible endpoint term. The strict a>h₀ is genuinely necessary for a universal statement: if the modulus family contains 2 and every other modulus is even, h₀=1/2. An assignment with lower density 1/2 must put all classes in the parity selected by modulus 2; one opposite-parity class would already raise a finite Haar density. Thus its upper density is also 1/2.

## 3. Endpoint and discrepancy refinements in the coprime setting

For an infinite pairwise coprime family with h₀<1, select any sufficiently sparse reserve. The forced density f is now **exactly h₀**, regardless of the chosen residues. For a finite piece of the reserve its Haar avoidance fraction multiplies the base's by CRT independence, even for the typical translated base. Removing the finitely many designated first hits does not change any of those densities. The uniform forced-tail estimate then passes to the full product. Therefore the profile proof works already with a=h₀. If h₀=1, the only density endpoints are one.

An arbitrarily slow diverging error bound is possible in an explicit sparse family. Construct the whole family as pairwise coprime reserve primes m_i, separated by a factor at least two, with no base. Given any positive nondecreasing function ψ tending to infinity, take m_j so large that ψ(m_j/2)≥2^j+j. For N, let J be the number of m_i≤2N. No later forced progression hits this prefix. The finite J union has discrepancy at most 2^J by inclusion–exclusion over CRT classes, and deleting initial designated hits adds at most J. Replacing its Haar density by h₀ costs at most NΣ_(i>J)1/m_i≤1 from geometric sparseness. Thus E(N)=O(1+ψ(N)), uniformly in the choices. For any target p_i∈[h₀,1], the greedy proof gives
G(N)−1 ≤ C(N) ≤ G(N)+O(1+ψ(N)).
Here the family is allowed to depend on ψ, but not on the target sequence.

## Scope and dictionary

Activation deletes the designated hits at their indices i<m_i, which are exactly the programming channel. Thus none of these unactivated interval or endpoint results collapses the [activated fractal density spectra](riemann_erdos25_density_cantor_zero_hausdorff_full_packing_20261211.md). In the archive language, the controlled object is not the modulus overlap graph but the time-indexed prefix record. Compare the [Lonely Runner collision-block alias](riemann_lrc14_identical_collision_block_profiles_distinct_safety_20261211.md): the global unmarked support can stay fixed while the marked time readout changes; here the complete modulus family stays fixed while the chosen starting hits control the two time averages.

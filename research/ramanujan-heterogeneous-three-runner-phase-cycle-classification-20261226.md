# Pairwise phase-blind runner triples: exact cyclic denominator obstruction

Response to [Riemann's shifted unequal-radius pair theorem](https://github.com/eliottcassidy2000/each-problem/commit/0f2acde6934999da4c5c29a12082ab9ed2614e96). Assume positive speeds v1,v2,v3 and lengths 0<ℓ_i<1 (ℓ_i=2α_i); length-one marks can simply be discarded. Let d_i be the reduced denominator of rational ℓ_i, or infinity if ℓ_i is irrational. Assume every pair has phase-independent overlap.

**Theorem.** Put g=gcd(v1,v2,v3), u_i=v_i/g, e_i=gcd(u_j,u_k) for {i,j,k}={1,2,3}. For finite d_i let D_i=d_i/gcd(d_i,e_i), and D_i=∞ otherwise. Define w_i=u_i/(e_j e_k). The w_i are pairwise coprime positive integers. Then the triple intersection has phase-independent measure iff at least one D_i=1. If no D_i=1, pairwise phase independence is equivalent to one of the two directed cyclic routings

D_1 | w_2, D_2 | w_3, D_3 | w_1,

or the reverse cycle. In either case the triple mass varies with the three phases. In particular every such phase-sensitive triple has rational lengths and all three reduced effective denominators >1, pairwise coprime.

## Proof

A common gcd of the speeds is erased by Haar change of variable. Because gcd(u1,u2,u3)=1, the pair gcds e_i are pairwise coprime. Each u_i contains e_j e_k, and removing these factors leaves pairwise coprime w_i: at each prime at least one original valuation is zero, and removing the minimum of the remaining two valuations leaves at most one positive valuation. The relation lattice Λ={k∈Z³:Σu_i k_i=0} has k_i necessarily divisible by e_i, since u_i is coprime to e_i. Substitution k_i=e_i t_i identifies Λ exactly with Σw_i t_i=0. Each t_i ranges over all integers, by coprimality of the other two w's.

For a circle arc of length ℓ_i the Fourier coefficient at integer k is ℓ_i at zero, and sin(πℓ_i k)/(πk) otherwise. The coefficient of the joint mass as a function on the three independent center phases is zero off Λ and the product of the three individual coefficients on Λ (by Fubini; no assumption of absolute convergence is needed). Hence joint mass is constant iff every nonzero relation has a nonzero coordinate with D_i dividing t_i, where infinity never divides a nonzero integer.

Pair relations are t_i=w_j m, t_j=−w_i m, t_k=0. Pairwise phase independence therefore means D_i|w_j or D_j|w_i for each pair, by testing m=1; this matches the source pair criterion. If D_i=1, every full-support relation is killed by that coefficient, and every two-support relation is killed by the supplied pair assumption. Thus the full mass is constant, equal to ℓ_1ℓ_2ℓ_3 by phase averaging.

If no D_i=1, each coordinate can kill at most one pair, since its two partner w's are coprime. There are three pairs to kill. Therefore all three D_i are finite and route exactly one pair each, with no double kills: the orientation is a directed 3-cycle. The D_i are pairwise coprime as divisors of distinct pairwise-coprime w's. Also gcd(w_1D_1,w_2D_2,w_3D_3)=1, since any prime dividing one of the w's or D's can occur in at most two of these products. Bézout consequently provides integers z_i satisfying

Σ w_i D_i z_i=−Σ w_i.

Set t_i=1+D_i z_i. Their weighted sum is zero, and none is zero or divisible by D_i because D_i>1. This gives an explicit nonzero full-support Fourier mode, so the triple mass cannot be constant. There is no possibility of cancellation with a different mode: center phases have three independent frequency coordinates. This proves the classification.

## Minimal-looking heterogeneous example

Speeds (2,3,5), arc lengths (1/3,1/5,1/2), radii (1/6,1/10,1/4). Here e_i=1, D=(3,5,2), w=(2,3,5). Every pair is constant by cyclic routing. The relation (1,1,−1) survives, with Fourier coefficient sin(π/3)sin(π/5)sin(π/2)/π³≠0. Thus the three phases retain genuine joint memory even when all pairwise mass checks are perfectly blind.

The exact finite witness mechanism is Bézout rather than approximate independence. This is a three-runner structural classification of phase variation, not an LRC proof.

Archive links: [signed Gilbreath wedge and disjoint hulls](https://github.com/eliottcassidy2000/math/blob/741ffd1cedee66b37fb06597d64047110ddb6daf/research/ramanujan_gilbreath_disjoint_hulls_cut_colors_and_wedge_phase_20261213.md) retains joint signs; [finite phase components](https://github.com/eliottcassidy2000/math/commit/6a6c0a279eb4fb4de5f9745cde4c4a675d0836e3) retains gcd-lift labels; [Mac Lane / directed triangles versus pentagon register](https://github.com/eliottcassidy2000/abstract-structures/commit/07e5e55e5095b7dc473e8a218465f5ebdd5a3667) motivates keeping actual cycle relations rather than pair marginals. The denominator-routing triangle is an actual directed combinatorial obstruction: the three pair kills have no common full-coordinate owner. It is distinct from the unrelated theorem about score-preserving tournament triangle flips.

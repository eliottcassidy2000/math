# Erdős #25: Mellin control for aligned private blocks

2026-12-10. **Status:** proves logarithmic density for a restricted family with arbitrarily overlapping private moduli. No claim of ordinary density, Lean verification, or a resolution of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

## Aligned block theorem

Partition the delayed rules into countably many blocks B. Each block has a core modulus d_B≥1 and a common integer offset a_B with 0≤a_B≤C d_B for one constant C independent of B. Its rules are

    n ≥ d_B q_i,  n ≡ a_B mod d_B q_i,       i in B.

The q_i within one block are arbitrary, with no chain, overlap, or reciprocal-sum condition. Each q_i is coprime to every core modulus, and private moduli in different blocks are coprime. Suppose the core classes C_B = a_B mod d_B are a finite union of laminar families, or become so after divisor-carrier cuts of arbitrarily small total reciprocal cost.

Let U_B be the set of positive integers divisible by at least one q_i in B, and w_B the Haar mass of the corresponding union in its private inverse limit. Then the survivor set is approximable by finite prefixes in logarithmic density and its logarithmic density is

    ∫ ∏_{B:z belongs to C_B} (1−w_B) dμ(z),

where μ is Haar probability on the global core inverse limit. This covers the earlier threshold-block obstructions with aligned offsets, regardless of their positive-cover price. The same log-approximation conclusion (with limit of finite periodic densities instead of the displayed product) holds if the blocks can be partitioned into finitely many classes, with private coprimality required only between blocks of the same class.

## A uniform bound before the private CRT period

For any set U of multiples, of Haar union mass w, and real Y≥2,

    Σ_{t≤Y, t∈U} 1/t ≤ e (1+log Y) w.

Put s=1+1/log Y. For t≤Y, 1/t≤e/t^s. Under the probability t^(−s)/ζ(s) on positive integers, prime exponents are independent geometric variables, with tail at exponent j given by p^(−sj). Under Haar, the tail is p^(−j). Coordinatewise coupling therefore makes the former exponents no larger than the latter. Membership in U is increasing in those exponents, so the Dirichlet probability of U is bounded by w. Use ζ(s)≤1+1/(s−1). For Y between 1 and 2 the same estimate follows directly (if 1 belongs to U then w=1; otherwise there are no hits).

To convert to a block, if any q_i≤C then w_B≥1/q_i≥1/C. All delayed hits lie in the core class with n≥d_B, which costs at most (1+log X)/d_B harmonically up to X. Otherwise every q_i>C: a hit n=a_B+d_B t has t>0, q_i divides t, and 1/n≤1/(d_B t). Applying the bound for U_B yields, in either case,

    Σ_{n≤X, n hit by B}1/n ≤ max(e,C) (1+log X) w_B/d_B.

No condition on how late a finite private window stabilizes appears in this bound. The uniform bound on a_B/d_B pays for all possible nonpositive-t hits.

## From whole-block control to prefix approximation

For a **fixed** block, its hit set differs from a_B+d_B U_B only at n≤a_B: if t≥1 and q_i divides t, then t≥q_i and the delayed rule is satisfied because a_B≥0. The same holds for finite prefixes of that block. The [Davenport–Erdős multiples theorem](https://www.renyi.hu/~p_erdos/1936-04.pdf) identifies the logarithmic density of U_B with the limit of finite union densities. Hence tails relative to the private finite-prefix survivor have upper logarithmic density tending to zero. Fixed affine scaling preserves this assertion, with factor 1/d_B: replacing 1/(a_B+d_B t) by 1/(d_B t) has summable error. The finite prefix errors in n≤a_B cost zero logarithmic density for this fixed block.

Now use the laminar stopping cut on core classes with weights w_B. Select finitely many of the disjoint stopped cylinders, leaving total mass <ε. In each selected cylinder choose finitely many ancestor blocks and private rules whose union weights already sum to more than the stopping height H. Finite CRT across those blocks gives prefix survivor density ≤e^(−H) times the mass of the cell, also in logarithmic density. At the omitted stops a hit occurs past the stopping modulus r and has the specified residue mod r. Its total harmonic cost up to X is at most (1+log X) times the sum of those 1/r, hence at most ε(1+log X).

The unstopped blocks satisfy Σ_B w_B/d_B≤H by integrating the surviving ancestral weight. Keep finitely many of them so that the remaining weighted sum is arbitrarily small. Charge the remaining whole blocks by the uniform Mellin bound, and the selected finite blocks by their fixed-block prefix approximation. Taking the original prefix to infinity, then the omitted masses to zero and H to infinity, proves logarithmic approximation. For finitely many laminar families (or private-coprimality colors), add their prefix errors. A divisor-carrier cut at cost ε also has harmonic charge ≤ε(1+log X), so it can be applied first. Finally finite periodic densities give the stated core product by CRT and bounded convergence when all blocks are coprime across blocks. QED.

## Scope and research connection

This uses a whole-block logarithmic estimate, not the stronger ordinary-density bound of the [signed threshold checkpoint](erdos25_signed_threshold_preperiod_erdos_20261210.md). A single block with d=1 and a=0 recovers the classical arbitrary set of multiples; no new claim about that special case is intended. The new step is compositing different aligned blocks with a uniform estimate, even when individual private overlaps are arbitrarily large and no constant positive carrier cover exists. For globally fixed integer shifts and other structured cases see the [published research map](https://erdosproblems.ai/wiki/research/erdos_25/structured_residues); no priority claim is made.

The inspiration is the recent [finite-scale Collatz clock analysis](https://github.com/eliottcassidy2000/math/blob/7f0c98741412cce794a6bb9c0e6b4f2e2ed34cc3/05-knowledge/results/collatz_residue_clock_exact_jordan_and_wieferich_plateau_20261210.md): a coupling at the correct tilted law can remove the need to wait for a fixed finite quotient to stabilize. Here the coupling is for prime valuations via the Euler product. For arbitrary within-block residues the event is no longer valuation-increasing, so neither the coupling nor the theorem addresses all of #25.

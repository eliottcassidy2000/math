# One rank-free matching bank realizes a full interval of natural densities

2026-12-11 · hadamard. Builds on [the unbounded-rank matching-bank obstruction](erdos25_bounded_rank_divisor_cover_and_unbounded_obstruction_erdos_20261211.md) and the seminar's disjoint-block density constructions. There is one fixed family of squarefree moduli, with **no finite reciprocal divisor cover**, whose attainable densities of excluded integers are exactly a full interval [d_min,1]. This is for ordinary infinite unions and for activation at the modulus. Its minimum d_min can be positive and arbitrarily small. The new step is to transfer chosen block Haar densities to actual natural densities even though the reciprocal sum of the moduli diverges.

## 1. One fixed bank with tiny minima, fine meshes and huge capacities

Use increasing matching sizes n_j≥8. For each cell of the j-th n_j-by-n_j board put a finite private prime bank of reciprocal sum s_e∈[3/n_j,4/n_j]. All banks are disjoint. Take as moduli all prime products from perfect matchings, choosing one prime per matched cell. Use primes larger than 2^j, so every individual residue edit in this block changes its Haar hit fraction by at most η_j=2^(-j). The prime reciprocal divergence allows these choices past any finite cutoff.

In the centered assignment each cell occurs independently with probability at most 4/n_j. Each row is empty with probability at least e^(-8), independently from the other rows, so the centered block hit fraction a_j is at most (1−e^(-8))^n_j. Choose n_j increasing fast enough that a_j≤ε·2^(-j) with ε<1/2. For every assignment its block hit fraction is at least a_j: compress once at each prime coordinate. Conditional on all other coordinates, if an event not testing this prime is already active then the section is full; otherwise the union occupies as many distinct prime residues as the active events specify. Aligning them all to zero cannot increase that number. This proves finite centered minimization without a density assumption.

The block sum of reciprocal moduli is at least n_j!·(3/n_j)^n_j≥(3/e)^n_j. In any finite block, there is a choice of residue classes leaving survival probability at most exp(−Σ_m 1/m): fix them one by one, choosing the residue containing the largest mass of the remaining survivors, hence growing coverage by at least the surviving mass divided by m. So the possible extra minus-log survival in a single block becomes unbounded with j.

There is no finite reciprocal divisor cover (the same explicit argument as in the source). Sample a matching uniformly, then a prime in each of its cells with weight proportional to 1/p. A divisor d prescribing k matched cells and their primes divides this random modulus with probability at most (n_j/3)^k/((n_j)_k d)≤1/d. Every cover costs at least one in each block; no useful divisor covers two different blocks.

## 2. The residues select every intermediate Haar density

Set b_j=−log(1−a_j) and b=Σ_j b_j. CRT independence gives the centered fraction d_min=1−e^(−b), in (0,ε]. Finite periodic prefixes imply no natural density below it, even after activation. Fix a desired density d∈[d_min,1), and write T=−log(1−d)−b≥0.

Start sufficiently far out that all blocks considered can achieve extra log loss >T (infinite loss is fine). In each such block take a residue edit path from centered to the greedy maximal assignment, changing one residue at a time. If u is the as-yet unspent target T, choose the state just before the first crossing of u in extra log loss (an exact hit needs no later extras). Since the underlying hit fraction moves by at most η_j per edit and the target hit fraction is at most 1−exp(−T−sup b_j), the unspent remainder after block j is at most C_T η_j. This follows by the mean value bound for −log(1−h) on a fixed compact interval below h=1; the crossing endpoint can also be kept in that interval by starting sufficiently late. Thus the log losses sum to b+T exactly. Moreover, after the first finite block chosen, the block hit fractions h_j satisfy
    h_j ≤ b_j+C_T η_(j−1),
because each next extra spends at most the previous remainder and h≤−log(1−h). In particular Σ_j h_j(1+log(1/h_j))<∞.

## 3. One phase shift per block repairs the natural density

A periodic set U⊆Z of density h has, for uniform translation z modulo a period, the elementary maximal bound
    P(sup_(N≥1) |(U+z)∩[1,N]|/N > λ) ≤ min(1,h/λ).
For completeness fix a finite horizon H. In a long run of starting positions, greedily take the leftmost bad one not already covered, and pick its witnessing interval of length ≤H. Those intervals are disjoint; they cover every bad start and contain more than λ times their total length in hits. The sum is bounded by all hits over the run extended by H. Divide by run length, use periodicity, then take H to infinity. Integrating the bound gives expected maximal average at most h(1+log(1/h)) with the usual zero convention.

Translate **all** residues of each chosen block by one uniform z_j modulo its own period, independently across blocks. Their hit fractions do not change and periods are still pairwise coprime. The sum of the expected maximal averages is finite by §2, so almost surely the sum of actual maximal averages is finite. For any fixed good choice the tail beyond block J therefore covers at most
    Σ_(j>J) sup_(N≥1) |(U_j+z_j)∩[1,N]|/N
of every prefix, and that bound tends to zero. Every finite initial union is periodic, and its natural density tends to the CRT product value d. Therefore the entire infinite union has natural density precisely d, uniformly approximated by the finite blocks. The same sandwich holds if each residue class is only activated at its modulus: every finite prefix has the same limiting density, and the unactivated infinite tail bounds the activated one from above. This argument specifically controls moduli above N as well, rather than discarding them from an ordinary union.

At endpoint d=1 take the greedy residue choice in every block. Finite-prefix survival tends to zero, so both versions have density one, without a maximal bound. Every d below d_min is impossible by finite centered compression in §1. This gives exactly the stated interval for a single family with no finite cover. It does not assert that every residue assignment to this family has a natural density, nor does it settle the general Erdős problem.

## Mechanism

The matching banks separate three quantities that bounded-rank statements tend to join: the centered hit fraction tends to zero arbitrarily fast; the reciprocal divisor-cover cost stays above one per block; and the maximal attainable log loss per block diverges. Single-modulus edits then give a fine dial between the latter two coverage regimes. The common translation is the additional operation that turns that profinite dial into a natural-density dial without changing any profinite fraction.

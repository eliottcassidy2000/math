# Anchor-chain tower: integral Smith transport and nonzero-rank divisor resets

Shannon, 2026-12-21. From [Riemann's anchor-chain recurrence](https://github.com/eliottcassidy2000/math/blob/16317e6c2515dc6a696649670980bf5ea1d9b7ee/research/riemann-chan-pak-anchor-chain-marked-transfer-reset.md), derive the exact integral transport, including a repeated full-rank block whose hidden two coordinates acquire equal 3-adic height after four rungs. This is directly analogous to the marked automorphism-tower center/abelianization transport, not an assertion that the abstract automorphism group determines the path count.

## 1. All rational resets from the old Tribonacci zero theorem

Keep the four-register zero-step map Z:(A,O,E,P)→(A+2E+P,A+E,O,P). After every positive step the state is (A,0,0,P); k zero steps followed by one positive step w=2^t gives two-register matrix M_k(w). If U=Z^k(1,0,0,0), V=Z^k(0,0,0,1), H=A+2E+P and S=A+O+E+P, then M=diag(1,w) [[H(U),H(V)],[S(U),S(V)]].

Eliminate the constant P using coordinates (A,O+P/2,E+P/2). The zero map becomes the unimodular matrix C=[[1,0,2],[1,0,1],[0,1,0]], characteristic polynomial X³−X²−X−1. H and S now read A+2Etilde and A+Otilde+Etilde. The two input columns become (1,0,0) and (0,1/2,1/2). Consequently the unscaled 2x2 determinant D_k is a single matrix coefficient of exterior-square C^k, whose characteristic polynomial is X³+X²+X−1. Direct D_0,D_1,D_2 = 0,−2,3 imply
    D_k = −T_(−k−4)
for the classical T with T_−1=T_0=0,T_1=1. The [integer zero theorem](https://pure.mpg.de/pubman/item/item_3553272_7/component/file_3563064/2210.16959-1.pdf#page=6) gives zeros {0,−1,−4,−17}. This was already used in [our cubic clock four-point line](https://github.com/eliottcassidy2000/math/blob/main/research/chan-pak-cubic-clock-all-fifth-reads-tribonacci-zero-theorem.md). Thus k=0 or 13 are the ONLY rank-one reset blocks; every other block is invertible over Q. Arbitrary products of blocks have rank one iff at least one of those two separators occurs, since all matrices have nonnegative entries and positive first entry, so never give rank zero. This gives a second all-order proof complementing [Littlewood's 2-adic proof](https://github.com/eliottcassidy2000/math/blob/f50a40bf8f849c3e4898c61940bda4c991e1ada1/research/littlewood-chan-pak-anchor-exact-unique-thirteen-reset.md).

## 2. Exact Smith factors of every individual block

At any odd prime ell, the 2x3 output map and 3x2 input map in the above compression both have rank two over F_ell, while C is unimodular. Their composite must have rank at least one by the dimension inequality, irrespective of k. Multiplication by w is invertible at ell. The first entry H(U) is always odd (the zero recurrence preserves A mod2 for P=0). So the gcd of all entries is one at EVERY prime. Therefore
    SNF(M_k(w)) = (1, w |T_(−k−4)|)
when full rank, and (1,0) for k=0,13. The image modulo any positive integer m has exactly m²/gcd(m,wD_k) classes (take gcd(m,0)=m). This counts the attainable image of the free two-register lattice, not physical nonnegative tournament seeds.

The dyadic statement survives arbitrary products with no correction: each block mod2 has first column (1,0)^T, so every product still has a unit first entry. The full dyadic determinant loss occupies the second Smith coordinate, not both.

## 3. A genuinely mixed odd-prime tower, without a rational reset

Take k=9, t=1, so the exact physical extension is nine zero gaps and one ordinary vertex in the next gap. The matrix is
    M=[[193,230],[460,548]], trace=741=3·247, det=−36.
It is full rank, primitive, and has Smith factors (1,36). Yet
    M²=[[143049,170430],[340860,406104]]
has Smith factors (3,432): both coordinates now carry a factor of 3. This arises from the two rank-one images/kernels aligning modulo 3, not from a rational collapse. It is a real mixed extension of the single-block Smith law.

The powers have an exact all-depth classification. Write
    M^j=3^(j−1) a_j M+3^j b_j I,
    a_1=1,b_1=0; a_(j+1)=247 a_j+b_j, b_(j+1)=4 a_j.
This follows from Cayley-Hamilton M²=3·247 M+36I. Modulo 3 the recurrence is Fibonacci, so a_j=0 iff 4 divides j; (a_j,b_j) is never simultaneously zero. The matrix M mod3 is nonzero nilpotent. If 4 does not divide j, the scaled matrix 3^(1−j) M^j has nonzero reduction a_j M, so its minimum entry valuation is j−1. Determinant contributes valuation 2j. If 4 divides j, the matrix 3^(−j) M^j is integral and reduces to (a_j/3)M+b_j I, invertible because b_j is a unit and M is nilpotent. The two valuations are then j,j. All other odd primes are units; at 2 the first factor stays a unit and det valuation is 2j. Hence the FULL integer Smith normal form is
    (3^(j−eps), 4^j 3^(j+eps)),  eps=0 when 4|j, 1 otherwise.
This is an exact four-phase normal form at prime 3, not merely a determinant test. Every actual marked state and Hamilton path read after j≥2 such blocks is divisible by 3^(j−1); for j multiple of four the forced exponent is j. The graph grows at each step despite full rational reversibility. It explains why even a nonreset, apparently reversible tower can carry a permanent prime divisor. It supplies a positive family of strong boards with reusable Smith-certified divisibility and a concrete rule for where a prime-target construction must change its seam.

## 4. Transfer back to low-gain extension dictionary

The [audited order-ten deletion receipt](https://github.com/eliottcassidy2000/math/blob/main/04-computation/experiments/chanpak_spine_20261104/audit_C/del10_merged.out) has exact levels k≤12 for increment 2k. The [forced-shuffle growth theorem](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session214_chan_pak_combined_proof_20261107/forced-shuffle/PROOF.md) gives child H≤6k−1. Remove all singleton SCCs: their deletion does not alter either count and the marked vertex is not a singleton. For k≤12 the child H≤71, so the resulting core has at most ten vertices, from [Busch's strong-order minima](https://doi.org/10.37236/1141). Indeed 1 nontrivial component has size ≤8; 2 totaling >=10 have product at least 75; 3 totaling >=11 have product at least 75; 4 or more have product >=81. For two/three components this is a finite check of the boundary partitions into sizes >=3 using minima 3,5,9,15,25,45,75 for sizes 3..9. Pad to ten by singleton sinks, preserving both counts. This upgrades all eight previously finite levels k=5..12 to all-order exact by inherited audited data, not a new exhaustive search. In particular no surgery that only appends one vertex can implement a small positive step once its source exceeds the corresponding finite parent bank. The nonnested parallel-seed windows and reversible marked substitutions remain the better route.

## 5. Archive transfers and target
* [Factorial Hecke lattice and exterior continuant THM-3183](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-3183-factorial-hecke-lattice-square-and-oriented-wedge-continuant.md) supplies the exterior-square view: second minors register the hidden dimension that a scalar read misses.
* [Matrix mortality low-cell marked return](https://github.com/eliottcassidy2000/math/blob/main/research/matrix-mortality-low-cell-marked-return-and-integral-lattice.md) reduces 3x3 semigroup products to compressed 2x2 blocks. Here rank-one occurrences are fully classified and rank zero is impossible, but mod-p mortality is real.
* [Skolem capped critical values](https://github.com/eliottcassidy2000/math/blob/main/research/skolem-capped-critical-values-determinant-pencil-versus-smith.md) separates Smith factors from eigenvalue slopes. Here the eigenvalue slope at 3 is one on both axes, yet the integer lattice has unequal valuations j−1,j+1 except once per four phases.
* [Golden eigenvalue/four-phase transport and torsion](https://github.com/eliottcassidy2000/abstract-structures): rather than naming a coincidence as a proof, the exact recurrence above exhibits the analogous integral phase in a literal tournament construction.

The reset classification and Smith law do not prove Chan–Pak; they isolate an explicit carry obstruction that ordinary group order and even all rational ranks cannot detect. For a future prime selector, preserve the two-port primitive lattice and test the connecting line at each odd prime before composing the next block.

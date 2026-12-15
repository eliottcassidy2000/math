# A square-root sieve for Fermat offsets

**Proved:** for every Fermat rung D=M²+1=2^(2^r)+1 with M an integer (r≥1), in every real interval of length H≥2 the number of integer h for which 2Mh−h²+1 is an integer square is O(√H), with an absolute constant independent of rung and interval. The proof uses the complete square test in each odd-prime multiplication table, not only the two neighbor rows. This does not imply a second orientation.

## The full conic test

Write f(h)=D−(h−M)², and fix an odd prime p not dividing D. The number ν(p) of possible residues h such that f(h) is a square or zero is
`ν(p) = (p − χ_p(−1) + 1 + χ_p(D))/2 = p/2 + O(1)`,
where χ_p is the Legendre character including χ_p(0)=0. Indeed Σ_x χ_p(x²−D)=−1: count y²=x²−D by writing (x−y)(x+y)=D, with exactly p−1 pairs. Also there are 1+χ_p(D) zero values of f. The summation counts the full conic, whereas the earlier neighbor sieve tests just f(1)=2M and f(−1)=−2M. For example M=256,h=8 passes both neighbor checks (7 and 3²) and the 2-adic square test, since f=4033≡1 mod 8; but f≡3 mod 5 rejects it. In particular the new rows are genuinely stronger than the original sieve, not merely a sharper use of the same surviving data.

## Why the resulting bound is uniform in the rung

For every prime p|D, the order of 2 modulo p is 2^(r+1). Thus p≥2^(r+1)+1, and
`Σ_{p|D} (log p)/p ≤ (log D)/(2^(r+1)+1) < 1`.
Removing the bad primes costs a bounded amount in the weighted larger-sieve denominator, even if a rung is highly composite. In fact at p|D and p≡1 mod 4 the conic degenerates to a square at all h, making this exclusion necessary in the raw conic test.

Here is the pair-difference proof. For Z≥2 surviving offsets in an interval of length H, the sum of log|h−h′| over unordered pairs is at most Z(Z−1)log H/2. Modulo each good odd prime, at least (Z²/ν(p)−Z)/2 pairs agree by Cauchy–Schwarz. Their pair differences are divisible by the respective primes, and all these prime contributions fit under the preceding sum. Hence, with sums over good odd primes p≤Q,
`Z(Σ (log p)/ν(p) − log H) ≤ Σ log p − log H.`
Since 1/ν(p)=2/p+O(1/p²), Mertens' prime sum and the bounded bad-prime loss give Σ (log p)/ν(p)=2 log Q+O(1) uniformly. Taking Q=C√H with a sufficiently large absolute constant makes the denominator at least 1. The numerator is O(Q) by Chebyshev. Cases Z≤1 are automatic. The ordinary neighbor-only O(H/log H) bound is eventually weaker; neither forces a second point or a second orientation. The endpoints h=0 and h=2M illustrate why no uniform uniqueness assertion can hold in arbitrary windows.

Reference for the pair-difference method: [Gallagher's larger sieve as stated and used by Pomerance, Sárközy and Stewart](https://math.dartmouth.edu/~carlp/PDF/paper68.pdf#page=2).

## Prime powers retain a sign that a product symbol loses

For odd p and M=S² a power of two, f(±1) reduces modulo p^k to ±2S². Thus the individual row at p|h−1 demands χ_p(2)=+1, and that at p|h+1 demands χ_p(−2)=+1. Hensel lifting of a nonzero square root gives exactly two roots at each p^k. At p^k∥h, f(h)−1=h(2M−h) has valuation k, because p∤2M. For any integer witness b, exactly one of b−1 and b+1 has valuation k. For h=0 use the exact roots ±1 instead of a finite valuation. The sign at a single prime is a marked choice, not a globally chosen integer orientation. Multiplying the character reads would discard canceling failures; combining admissible prime-power roots by CRT retains a branch at each prime but does not give an integer solution of the original height equation.

In mod-8 order (1,3,5,7), (χ(2),χ(−2)) takes values (++),(−+),(−−),(+−). This is an isomorphism from the odd unit multiplication table mod 8 to the two sign bits with componentwise multiplication. As exact octant readout,
`χ_n(2)=√2 cos(nπ/4),   χ_n(−2)=√2 sin(nπ/4)`
for positive odd n (Jacobi convention), or for any odd residue if read as Dirichlet characters. Both signs change under shift by 4; modulo 8 they return. This is a two-bit scalar trace of the octant rotation, not an eight-step arithmetic orbit or an application of Bott's homotopy theorem.

Archive: [marked Bott periodicity](../05-knowledge/results/collatz_bott_marked_periodicity_20261007d.md) separates the period of Clifford algebra type from marked arithmetic return times; [eighth wedge and Clifford signs](../05-knowledge/results/eighth_wedge_xor_octonion_schoenfeld_20261206/README.md) provides the sign-forgetting comparison. Here the analogous lost datum is the prime-indexed character vector, not the dimension of a stable module.

## The signed affine rows and actual Collatz shortcut

The advertised same-sign affine reads (n−1)/6 for n≡1 mod 8 and (n+1)/6 for n≡7 mod 8 are integral *only* on n=24k+1 and n=24k−1 respectively. Both give 4k. These are valid signed table coordinates, not odd predecessors for the ordinary Collatz branch: the corresponding solve of 3x±1=n gives x=8k, which is even. The true accelerated odd Collatz map A(n)=(3n+1)/2^{v₂(3n+1)} has v₂ exactly 2 on the entire 1 mod 8 row, and exactly 1 on the 7 mod 8 row. On the aligned integral subrows its images are 18k+1 and 36k−1. The negative affine map swaps the two 2-adic guards. This uses signed branches and a retained valuation, as in the [archive's mod-six row braid](../05-knowledge/results/collatz_mod6_20260917_row_braid_typing.md).

There is a small, exact interaction with the conic. At M divisible by 4, any odd offset with a square witness must have h≡±1 mod 8 by reduction modulo 16. Every power-of-two square M is 1 modulo 3, and f(h) is a nonsquare precisely at h≡1 mod 3. Thus the odd survivors lie in {9,15,17,23} mod 24 before further sieving. In particular the aligned +1 mod 24 affine row is vetoed, while the −1 mod 24 row is not vetoed by these two local tests. This is a real local orientation asymmetry, not a certificate of existence. The other three odd classes are not captured by the paired integral affine reads.

Next test: examine non-anchor orientations in windows sized by the height after applying this full conic sieve, with the dyadic witness and each odd-prime branch stored separately. The square-root bound is an upper bound; do not infer a lower bound or a Collatz descent from it.

# Signed Collatz multiplication tables: an exact joint seam law

**Status: PROVED for finite marked paths.** Neither positive Collatz convergence nor classification of negative integer cycles is proved here.

## A two-sided graph and two meanings of overlap

On signed integers use the original unhalved odd rule, x → 3x+1 for odd x, x → x/2 for even x, and label the outgoing arc by the whole table modulo |4x+1|. The labels are all distinct and run over all positive odd moduli. The vertex 0 has the table modulo 1 and a loop. In positive coordinates n=|x| on the two sides, write s=sign(x), T_s(n)=3n+s if n is odd and n/2 otherwise, and m=4n+s. The minus side begins 1→2→1, 3→8, 4→2, carrying 3,7,11,15 as requested. With these disjoint coordinates the positive cycle 1→4→2→1 carries 5,17,9. The labels 3,15,7 for that cycle are obtained from the shadow chart 4n−1 on the positive side, but using that chart on both sides repeats labels.

* **Literal origin-aligned squares.** For distinct odd a<b, a≥3, the largest common square on identical addresses 0,…,r has r=⌊√(a−1)⌋. Before the first wrap, both tables show the integer product. At (⌈√a⌉,⌈√a⌉) the product is at least a and less than 3a. Equal outputs would require the product to equal their common remainder modulo lcm(a,b), which is at least 3a, impossible since the remainder is less than a.
* **Arithmetic seams.** If a shared table preserves +, ×, and 1 (not only × or a relabeling of the square), the largest common quotient is the table modulo gcd(a,b). The universal common cover is modulo lcm(a,b), by the Chinese remainder theorem in its noncoprime form. Consecutive tables in the unhalved graph have no nontrivial quotient in common: on an even step 2m'=m+s, and on an odd step m'=3m+2s with m odd. The common cover there is just the direct product, so it imposes no constraint on a pair of residues. A shared visible patch is not a shared residue register.

## All pair seams of a marked path

The formulas also work on the shortcut graph that immediately halves an odd output. At step h record the triple (a_h,b_h,c_h), equal to (1,1,1) for even, (3,0,2) for unhalved odd, or (3,1,3) for shortcut odd. Then 2^b m'=a m+s c. For any subword i→j compose its affine map as

    D_ij m_j = A_ij m_i + s B_ij
    start with (D,A,B)=(1,1,0)
    append (a,b,c) by (D,A,B)→(2^b D,a A,a B+c D).

Consequently gcd(m_i,m_j)=gcd(m_i,B_ij). This integer is the size of the maximal arithmetic seam. It depends on the marked word AND the initial residue, not on the marked word alone.

In fact there is an exact parametrization of the entire matrix of seam sizes for any finite realizable word. Put L=lcm of the positive B_ij over i<j. Evaluate the prefix formula for m_i modulo L from each m_0 modulo L, using the inverse of the power of two. Then take gcd(m_i,B_ij). This produces every matrix, with no spurious profiles: a realizable word contains a full class of heads modulo a power of two. One can see this by taking sufficiently many low bits to survive all prescribed divisions and parity tests. Since m_0=4n+s and L is odd, CRT realizes every residue of m_0 modulo L by infinitely many positive heads of the given word. In particular for a single pair every divisor of B_ij occurs as its exact seam size.

### Why individually possible seams need not glue

For a fixed odd q coprime to 3, define the prefix phase r_i=−s B_0i/A_0i modulo q. The sites whose tables have a quotient modulo q are **exactly one block** of equal phases, or none if the chosen head misses every block. Thus a pair can share that quotient iff its phases agree, equivalent to q dividing B_ij. But two independently possible pairs in distinct phase blocks cannot occur together. With six sites on a pure halving path and q=5, pairs (0,4) and (1,5) are individually possible, never jointly. Exact density among the heads of the word for at least one such pair is the number of phase blocks of size at least two divided by q. At q=3^e the test is still exact: solve A_0i m_0=−s B_0i modulo q as an empty set or a single residue cylinder modulo 3^(max(e−v3(A_0i),0)). The cylinders are nested or disjoint, and the other prime powers can be combined by CRT.

### Arbitrarily late seams on strictly descending paths

For a pure halving segment of length k the prefix seam is gcd(m_0,2^k−1). Given any odd q>1, choose 2^d|n with q|m_0, for d=ord_q(2). The first q-seam from the head is exactly at d, despite strict descent and trivial adjacent seams. For q=2^d−1 and d≥2, the order is exactly d. For example, +736→368→184→92→46→23 gives m_0=2945 and m_5=93, with gcd 31; the q=31 seam first appears at step five. It is an exact arithmetic overlap, not an orbit return.

## Sources and replay

This uses the archive's [signed table addresses](../05-knowledge/results/chanpak_collatz_norm_clock_20261115/TABLES.md) and the [same-address affine budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md), but changes the question from recovering an edge in one fixed table to comparing the tables along a path. The use of affine parity words is classical (see [Bernstein–Lagarias, The 3x+1 Conjugacy Map](https://websites.umich.edu/~lagarias/doc/bernstein.pdf)); the seam is not a new test for actual periodicity.

Finite check: for n=1,…,512, both signs and both timing conventions, generate 8 successive steps. For every pair i<j compose (D,A,B) from the true steps and check the affine identity and GCD. This gives 73,728 pair checks. For odd 3≤a<b≤61 check every newly added row of the common literal square until the first mismatch (435 table pairs).

Next test for proof work: seek an ordered carry or height mark that can coexist with the phase blocks yet cannot recur along an unbounded positive orbit. Local seams alone cannot supply it; the descending family already realizes unbounded seam delays.

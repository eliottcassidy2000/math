# A physical one-arc switch for the joint prime clocks

This continues the [19–37 orientation and two-clock selector](../prime_clock_orientation_19_37_20261208/README.md), and [the all-height 19→37→73 ray](../chanpak_prime_geometry_harmonic_19_37_20261208/README.md). The point is to implement independent modular choices in actual tournaments, and state exactly which absolute targets this gives.

## One arc switches the two-cover reading and not the baseline

Write (H,Q) for the Hamiltonian path count and the **ordered** two-cover count allowing empty slots. On vertices 0,…,6, enumerate pairs (i,j), i<j, by increasing j and then increasing i; bit 1 orients i→j and bit 0 the opposite. The two masks 1716652 and 1716524 differ only in bit seven, the pair (1,4). Their exact profiles are

    (73,1088)=(73,2^6·17),     (73,1028)=(73,2²·257).

The replay computes both by subset dynamic programming and checks the arc. Thus 73, the third height of the old signed-doubling ray, now has an actual neutral change in the ordinary count. The two response odd parts are the Fermat primes 17 and 257. A smaller-baseline comparison uses masks 1154 on six vertices and 422960 on seven, with (31,328) and (31,596); this is a replacement, not a single arc flip. The same modular calculation works for that pair (phase mismatch seven).

## One outer reversal reads the absolute sum

For nonempty T, put u ahead of T and v after T, then reverse just u→v to v→u. The paths not using that arc contribute H: paths in the ordered join never used u→v consecutively. Paths using it correspond bijectively to ordered covers by two paths in T: the first runs before v, the second after u, either allowed to be empty. Thus the exact new count is H+Q. This is a literal tournament and is strong (the seam closes any spanning path through T). Both H and Q multiply under ordered joins, since in each slot a path visits the joined blocks in their prescribed order, once per nonempty block. A singleton multiplies Q by 2 and leaves H alone.

Take L≥17 copies of the seven-vertex bank, reverse the marked arc in b of these, insert a singleton chain of length a, and then read at the outer seam. The **exact** count is

    73^L + 2^(a+6L−4b) · 17^(L−b) · 257^b,
    with 0≤b≤L and a≥0.

At fixed L, look at the residual N−73^L. The ratio 1028/1088 is a unit modulo both 19 and 37. The difference between its base-2 logarithms (37 log minus 19 log, mod 18) is 5, prime to 18. Indeed the log coordinates of 1088 are (16,13) and those of 1028 are (1,21), so the difference of the two increments is 5. Hence the 18 choices b=0,…,17 select the relative phase; the 36 choices a=0,…,35 select the common phase. The operation realizes each of the 648 unit residual classes exactly once on that rectangle. These are independent *after subtracting the same physical baseline*, not independent labels on a family of unrelated hosts. Neither response contributes an unavoidable common factor with 73^L. Already the setting (L,b,a)=(1,1,1) gives the prime count 2129 (trial division through 46), realized on ten vertices.

## What is and is not an absolute selector

For a fixed L the construction has a complete inverse, not just a modular test. Given positive Δ=N−73^L, b must be v_257(Δ), v_17(Δ) must be L−b, no other odd prime factors may remain, and a=v₂(Δ)−6L+4b must be nonnegative. If these tests pass, the construction above produces the prescribed N exactly. Over all L, this is still at most O((log X)^3) distinct counts below X: L,b,a are each O(log X). Enlarging a bank of this form does not replace an absolute carry.

There is an all-order obstruction to an obvious repair. The Rédei–Berge ordered-cover identity gives Q≡(−1)^n H mod 3 on an n-vertex tournament: a packing with c disjoint directed odd cycles on lengths ℓ_i and s singletons contributes 2^c to H and 2^c·2^(s+c) to Q, and s+c≡n mod 2. Thus a change of core on the same number of vertices that preserves Q *exactly* changes H by a multiple of 3, never by 2. For a Q-preserving pair with baseline H,H+2, the orders must differ in parity and the lower H must be 2 mod 3. This obstruction is about the requested repair interface, not about general single-arc +2 moves or about matching only modulo 19 and 37. A source and sink pair is not a way around it if the new total order still has the same parity.

## What the next reservoir has to supply

Append a further arbitrary nonempty physical core with profile (h,q) before reading at the seam. For a fixed bank setting write A=73^L, B=2^(a+6L−4b)17^(L−b)257^b. The count is now Ah+Bq, with gcd(A,B)=1. For prescribed odd N this cuts the unknown h down to a single bounded arithmetic progression:

    h ≡ A^(-1)N (mod 2B),    1 ≤ h ≤ N/(A+2B),
    q = (N−Ah)/B.

Here q is even and at least 2h by the two empty-slot choices; the h progression includes only odd h. Any physical profile on this progression solves the absolute target. Conversely a residue controller alone cannot certify that this progression contains a physical profile. For a local change preserving the bank, the exact repair is A Δh+B Δq=±2, so allowing correlated movement in both coordinates is arithmetically possible but requires a physical profile. This, or an order-parity-changing constant-Q move, is the remaining ingredient. The common-clock bank is no longer hypothetical.

Primary background: [Rédei–Berge symmetric function, odd-cycle expansion](https://arxiv.org/abs/2307.05569). The replay verifies the two small clock banks, the one-arc difference, two closed counts, and all 648 modular addresses.

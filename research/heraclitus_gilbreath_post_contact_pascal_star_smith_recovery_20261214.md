# The post-contact Pascal star restores the Smith factors, not the prime sign read

[Littlewood's Pythagorean-contact theorem](https://github.com/eliottcassidy2000/math/blob/a600ffea492e25e0bc769e6fff5624d0151ad8e8/research/pascal_pythagorean_contact_sierpinski_shell_tournament_smith_gilbreath_20261214.md) finds the first difference between an open disk and its square in the carry-free matrix. It can create an index of 2 or a nullspace. Moving *past* that contact gives a different phenomenon: a whole range of disk cuts delete an increasingly branched star, yet their integer Smith factors are all 1 again. On actual prime triangles the lost directional reads can still change the mod-8 reconstruction. This develops the distinction between geometric bandwidth and marked cooling information in the [radial Sierpiński staircase](https://github.com/eliottcassidy2000/math/blob/503e5c973040d05ddb611c6a727f6fdf2c6ed30d/research/heraclitus_gilbreath_sierpinski_radial_staircase_panel_moments_20261214.md).

## Exact geometry after the first contact

Let M=2^(2m−1), S=2^m, h=S+r, R=M−h, and A=R−1. Assume m≥3 and

    S ≤ h,     (h+3)^2 < 4M+4.

Inside the principal square 0≤i,j<R, the open disk of radius R deletes exactly the symmetric star

    (A,y), (y,A),  where y=S+u for u a binary submask of r.

There are 2^(1+popcount(r)) deleted matrix entries. The cutoff is the first threshold for a possible deletion with neither endpoint A: when the inequality fails in this thin-shell range, the complementary pair (A−1,h+1) already lies outside the open disk. This identifies the end of the one-center formula, not every later contact.

Proof: on the no-carry mask i&j=0, we have i+j≤M−1. With both coordinates at most A−1, the largest squared norm is (A−1)^2+(h+1)^2, attained by the complementary pair. This maximum lies strictly below R² precisely under the displayed inequality. At coordinate A, the other coordinate is a submask of h=S+r. Any submask that contains S already has square at least S²=2M>2R−1; any one without S has size at most r and r²<R−1 from the displayed bound and r<h/2. Thus precisely the listed leaves are lost. The hypotheses make A−1≥h+1 and r<S−1.

## Integer inverse, not just the determinant

Let B_(i,j)=1_(i&j=0) on the full square, K=B^(-1), e=e_A, and v the sum of the unit vectors at the leaves. The open-disk matrix is B−ev^T−ve^T. From the archived factorization B=Z D Z^T, with Z the submask zeta matrix and D_(t,t)=(−1)^popcount(t), one gets e^T K v=0: A is maximal in the numerical prefix, and no leaf is a submask of A.

The coordinates of Z^(-1)v vanish unless t has its S bit set and t&r=0; on the surviving coordinates their square equals 1. This follows by summing (−1)^popcount(u) over u⊆t&r. Consequently

    v^T K v = Σ_(t in [0,R), t&S≠0, t&r=0) (−1)^popcount(t) = 0.

Indeed A has S bit 0. Any t with S bit 1 must be in an earlier full block of length 2S. In every such block there is at least one bit below S not forbidden by r, and toggling it pairs the signs. The rank-two update therefore has determinant ratio 1. More explicitly, for α=K_(A,A), the inverse is the integer matrix

    K + (Ke)(Kv)^T + (Kv)(Ke)^T + α(Kv)(Kv)^T.

This is exact even when the star has many leaves. It proves that all Smith factors are 1 throughout the band. At the preceding first contact h=S−1 the determinant ratio was instead 0 or 2, alternating with m. Matrix invertibility does not assert that discarding those *marked sign gates* preserves the original prime observer.

## Consecutive-prime replay

Use the first M primes including 2. At a removed cell (x,y), inspect the parents (t,y),(t,y+1) on the absolute-difference array with t=x−1. It can pay a lift-sign bit exactly when their absolute difference is 2 mod 4; the bit is 1 when the left parent exceeds the right parent. Only cells on the marked no-carry carrier are included. This is Littlewood's same mod-4-to-mod-8 observer, not a new wall-height calculation.

| M | h range | Open matrices unimodular | Cases with omitted sign XOR 1 |
|---:|---:|---:|---:|
| 32 | 8 | 1 | 1 |
| 128 | 16–19 | 4 | 4 |
| 512 | 32–42 | 11 | 5 |
| 2048 | 64–87 | 24 | 16 |

At M=128, the respective stars delete 2,4,4,8 entries; the active mod-4 signs number 1,3,1,3, and every one of their XORs is 1. Thus even restoring a perfect integer Smith spectrum does not restore the marked wall read.

### Reproduction

For each row of the table, take S=sqrt(2M), loop h from S while (h+3)^2<4M+4, set R=M−h and A=R−1. Enumerate the leaves with the loop u=r; u=(u−1)&r, including u=0 before stopping, and mark both orientations. Sieve primes to 30,000, take the first M including 2, and generate the exact rows by adjacent absolute differences. For each mark, test output modulo 4 and XOR the qualifying parent comparison as above. A direct square-mask loop checked the deleted entries at M=32,128,512 (576, 48,846 and 2,481,985 candidate cells across the respective stars). The signed-superset sum for v^T K v was separately evaluated as zero for all displayed stars.

This gives an exact thin-shell obstruction to using Smith recovery or a Gauss circle site count as a replacement for phase transport. It supplies no asymptotic bound on actual prime-gap cooling.

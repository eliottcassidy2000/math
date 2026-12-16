# An aliquot edge with a long Collatz shadow and phase-dependent table overlap

Write $s(n)=\sigma(n)-n$, and use the plus Collatz shortcut T. The archive's [20p aliquot ray](https://github.com/eliottcassidy2000/math/blob/00a9cd483df892195f0bbb9219d0ddb23e54a188/05-knowledge/results/aliquot_220_820_log_zeta_twelve_clock_20261209.md) already distinguishes an actual divisor-sum edge from an equal-divisor-sum candidate. The [signed square hinge](https://github.com/eliottcassidy2000/math/blob/00a9cd483df892195f0bbb9219d0ddb23e54a188/05-knowledge/results/marked_24_fork_aliquot_and_signed_hinge_20261207/README.md) distinguishes the signed marks −1,5,−7 from an orbit. Here each mark is reached by a different, explicitly constructed affine shadow. On those genuine aliquot pairs there is a complete formula for the common Collatz multiplication-table quotient.

## 1. The intersection parameter

For prime p coprime to a fixed d, the [standard multiplicativity of σ](https://www.math.ru.nl/~bosma/pubs/aliquot100.pdf) gives

    s(dp)=e p+c,  e=s(d),  c=σ(d)=d+e.

The two affine rays intersect at p₀=−c/(e−d), when this is an integer. Put g₀=d p₀, a *signed Collatz shadow*, not an aliquot orbit value. If p≡p₀ mod 2^H, both positive starts have the same first H parities as g₀. Indeed at time i, on that word, T^i(x)=(A_i x+B_i)/2^i, where A_i=3^(odd count). Evaluating at p gives

    x_i = g_i + d A_i(p−p₀)/2^i,
    y_i = g_i + e A_i(p−p₀)/2^i,
    g_i = T^i(g₀).

The difference increases by 9/8 on each chronological 110 block when the shadow falls into the −5 cycle. This uses 8 as the dyadic guard and 9 as the actual numerator multiplier, not a numerical coincidence.

Three kernels give the archived marks on genuinely different routes:

* d=2: e=1, p₀=3, g₀=6. The shadow hits +5 at step 2. On the actual residue progression use primes p≠3, not the intersecting parameter.
* d=20: e=22, p₀=−21, g₀=−420. The shadow hits −1 at step 15 and stays there.
* d=88: e=92, p₀=−45, g₀=−3960. The shadow hits −7 at step 17, then −10, −5, −7, … . Here σ(88)=15·12=180.

This accounts for all three marked values without making the old order (−1,5,−7) into a Collatz orbit. In particular +5 and −5 have the same square 25, but their next squares are 64 and 49. This is an explicit version of the square-hinge warning about erasing signs.

There is an independent obstruction to a real join: equality of any two affine Collatz branches, possibly at unequal times, would require e/d to be a product of integer powers of 2 and 3. For d=20 and 88 the ratios are 11/10 and 23/22. Thus each pair of branch times admits at most one accidental parameter p; at any fixed horizon all but finitely many primes in the chosen reduced residue progression have **no actual meeting** within that window, even across different times. The progressions contain infinitely many primes by Dirichlet's theorem. The exceptional set here does not bound the actual time until convergence.

## 2. A phase-dependent exact table seam

Use the board labels M_i=4x_i+1 and N_i=4y_i+1, and write $G_i=|4g_i+1|$. For both d=20 and d=88, $e-d=\gcd(d,e)$ is a power of two. The identity
$
\frac{e}{e-d}M_i-\frac{d}{e-d}N_i=4g_i+1
$
then gives the exact common board modulus
$
\gcd(M_i,N_i)=\gcd(G_i,A_i(p-p_0)).
$
Indeed the linear combination above, together with N_i−M_i, is an integral unimodular change of the two size readings. The dyadic factors in the difference have no effect on the odd gcd.

For the 88p ray choose primes p≡−45 modulo $13\cdot19\cdot2^H$. On the repeated shadow cycle (−5,−7,−10) the gcds are exactly (19,27,39). The factors 19 and 13 are selected at the initial prime, while the powers of 3 are already supplied by the ascent. Both positive trajectories keep following the same parity script and have no joins through the chosen horizon except the finite excluded primes above.

In the common positive wedge, equal entries lie precisely in the product bands $jL\le ab<jL+u$, where $L=M_iN_i/\gcd(M_i,N_i)$ and $u=\min(M_i,N_i)$. This is just equality of least residues. For each fixed finite horizon and all sufficiently large p, the ratio larger/smaller tends to 23/22. Thus the exact number of nonempty bands, **including the unwrapped band**, is $1+\lfloor 22\gcd(M_i,N_i)/92\rfloor$. To see a strict interior band is populated, take a=floor sqrt(jL) and b=ceil(jL/a): b fits in the wedge for sufficiently large u, and the error ab−jL is <a<u. The next band cannot fit. There is no equality at the limiting cutoff for these odd gcds.

Consequently the phase schedule is

    signed shadow      −5    −7    −10
    common quotient     19    27     39
    nonempty bands       5     7     10

This produces the ten-layer case from an actual aliquot edge and puts it beside two other layers counts in the same long ascent. It does not identify shared orbit vertices. All claims about the number of bands are for a fixed finite horizon and sufficiently large eligible primes, not uniformly in the horizon.

## 3. What the 20-step reverse receipt still sees

For 20p and its partner 22p+42, compare the marked odd cores $X=5p$, $Y=(11p+21)/2$. Choosing $p\equiv-21\pmod{19\cdot2^{21}}$ makes both cores follow the same first 20 parity bits as −105; their values agree mod 19 at every aligned step. They have the same first coefficient crossing at step 5 (prefix 11100, landing (27u+19)/32), and for large cores both actually drop there. Thus this is a separation of the *reverse register*, not a claim about missed starts of the combined compiler. Even the literal common mod-19 quotient occurs only at the two shadow phases whose board sizes are 627 and 703, within this horizon: common congruence of two size labels modulo 19 by itself is weaker than a shared mod-19 ring quotient.

The reverse receipts are different. One and only one core is 2 mod 3, so exactly one has an immediate smaller odd predecessor. The other may or may not have a deeper witness in the [20-step reverse compiler](https://github.com/eliottcassidy2000/math/blob/9bfcc2dae97ba12b9599eb3de2b6a5a3f7776b03/research/collatz-bidirectional-receipt-compiler-through-twenty.md). The compiler accepts 247889 of the 3^12 terminal ternary classes, all units: from a multiple of 3, every even predecessor still has a factor 3 and no odd predecessor can ever start. Each core is independently a *permutation of the unit classes as p varies*, although the two reads on the same p are not independent. CRT leaves these unit classes of p unrestricted under the fixed dyadic and mod-19 guards. Since the two acceptance sets cover all 354294 unit classes, their outcome table follows by inclusion-exclusion:

    only X accepted   106405
    only Y accepted   106405
    both accepted     141484
    neither accepted       0

So 212810/354294 = 60.06593…% of the unit phases give opposite 20-step reverse verdicts while the two arms agree at every one of the aligned mod-19 reads and every forward parity bit. This is an exact count of residue classes, and also their relative asymptotic proportion among primes by prime equidistribution in fixed arithmetic progressions. Aliquot inversion is a guarded affine formula on this prime ray, but an aliquot edge is not a Collatz induction edge. The ternary address of the actual marked integer is what we cannot erase.

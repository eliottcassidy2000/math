# The ghost sheets and the twin-prime rails

## Recovery

The earliest directly relevant trail I recovered in the repository search begins on September 17: [arithmetic braids and signed dynamics](../arithmetic_braids_20260917_collatz.md), [the mod-6 sandwich discrepancy](../collatz_mod6_20260917_sandwich_bias.md), and the [Pythagorean semicircle](../collatz_mod6_20260917_pythagorean_semicircle.md). September 21 supplies the [glued-XOR construction](../glued_xor_20260921_synthesis.md); September 24 the [signed inverse-tree transport](../collatz_procgen_20260924_inverse_tree_mod192.md); October 3 the [paired prime calculations](../paired_prime_collatz_20261003.md); October 5 the [two-sheet receipt](../collatz_two_sheet_receipts_20261005.md); November 13 the [fixed-valuation strata](../target_directed_cores_20261112/history/NEGATIVE_COLLATZ_STRATA.md); November 27 the [Cullen–Woodall signs](../cullen_woodall_signed_collatz_clocks_20261127/README.md); December 5 the [dyadic wheel](TWIN-WHEEL-CONDUCTOR-TILING-PRODUCT.md) and [first square stops](../seven_twentyone_twin_square_ogg_ladder_20261205/README.md). This is a recovered dated trail, not an exhaustive first-occurrence claim.

## Which sheets are ghosts?

Use T_ε(x)=x/2 on even x and (3x+ε)/2 on odd x, ε=±1. Negation satisfies -T_+(x)=T_-(-x). The signed extension that uses + on positive integers and − on negative integers, then fixes 0, folds to the ordinary **plus** magnitude map on both physical sheets. The complementary extension folds to the **minus** magnitude map on both ghost sheets. A different convention, extending T_+ everywhere unchanged, displays the plus magnitude sheet on the positive side and the minus magnitude sheet on the negative side. In any of these conventions 0 joins the diagrams but does not carry nonzero integer traffic. The small minus cycles through 1,5,17 (see [Lagarias's overview](https://arxiv.org/abs/2111.02635)) are present on the ghost sheets of the physical/ghost convention, not erased; this is not an assertion that no other cycles exist.

## Inside arrows preserve a sandwich; outside arrows do not

For an even center c, run the two endpoints simultaneously. Pick T_+ on the lower flank and T_- on the upper flank:
```
(c−1,c+1) -> (3c/2−1,3c/2+1)
```
These are the inward signs. The two outward signs instead yield (3c/2−2,3c/2+2), a cousin-prime candidate when the new center is odd and a pair of even flanks when it is even. Equal signs give a shift of the center by a half and change the gap to three. Inward signs are the only ones preserving the half-gap 1. Both original flanks were odd, so both of these shortcut branch checks are legal.

Each even center has unique factorization c=2^a 3^b u, gcd(u,6)=1. A step moves (a,b) to (a−1,b+1) and keeps u and a+b. Thus every after-mod-6 candidate belongs to exactly one finite rail beginning at 2^(a+b)u. The b=0 root is outside the mod-6 candidate region. The a=0 terminal center is odd, so its flanks are even and the inward-odd rule has run out. The center's odd-step rail is not the autonomous orbit of either endpoint alone.

The three small dyadic roots read:
```
2 -> 3                (1,3) -> (2,4)
4 -> 6 -> 9           (3,5) -> (5,7) -> (8,10)
8 -> 12 -> 18 -> 27   (7,9) -> (11,13) -> (17,19) -> (26,28)
```
Thus the first mod-6 successes 6,12,18 grew out of **two** small roots, not one. Root 4 is the only genuine twin center outside the multiples of six: an even c not divisible by 3 has a 3-divisible flank, which can be prime only if it equals 3, giving c=2 or 4, and c=2 has a unit flank. Root 8 is the prime-square exception, not an extra twin. For a pure dyadic root 2^r the 3-divisible flank is 2^r−(−1)^r, with v_3=1+v_3(r) by binomial lifting. For r≥4 its 3-part is at most 3r<2^r−1, so that flank cannot even be a pure power of 3. This recovers the exact dyadic 2,4,8 boundary from the older wheel. The first ordinary mod-6 failure 24 continues to 36: (23,25) becomes (35,37), moving the composite from upper to lower. There is no assertion that primality is transported by a step.

## The wheel of a whole rail segment

For a rail segment of L even centers, impose 2^L|c and 3|c. At prime p≥5 ignore the finite exception where a flank equals p. With r_p=3/2 mod p, the forbidden start residues are ±r_p^(−j), 0≤j<L. Let τ_p be the order of r_p in the unit group modulo sign. The forbidden set has exactly 2 min(L,τ_p) elements. Accordingly for any squarefree wheel W with prime factors ≥5 the exact number of surviving start residues mod W is
```
product over p|W of [p − 2 min(L,τ_p)].
```
CRT allows these choices together with divisibility by 3·2^L and even with exact v_2(c)=L. This is a rail-segment wheel, not the usual single-midpoint wheel.

| p | τ_p | starts surviving L=3 | starts surviving L=4 | survive arbitrarily many modular laps |
|---|---:|---:|---:|---:|
|5|1|3|3|3|
|7|3|1|1|1|
|11|5|5|3|1|
|13|2|9|9|9|
|17|8|11|9|1|
|19|3|13|13|13|
|23|11|17|15|1|
|29|7|23|21|15|

Thus mod 5 never adds a new exclusion as the segment grows; mod 7 forces 7|c for every three consecutive genuine twin centers starting above 8. Mod 13 attacks only four classes no matter how many laps are allowed. The structure is controlled by the multiplicative order modulo sign, not simply by the modulus size. The unsigned orbit is a binary-matrix walk with one 1 per row, and deleting the two forbidden columns on each lap is exactly the local filter. A prime generating the whole quotient eventually forces c=0 mod p, whereas a smaller orbit leaves permanently untouched nonzero cosets.

Exact finite sieve (center cap 10^7): the least starts giving runs of length 1, 2, 3, 4 are 6,12,108192,213360 (including 4 would only change the length-1 origin). The length-four example is 213360→320040→480060→720090. Check by a standard sieve through 10^7+1, then scan positive multiples of six and advance c↦3c/2 while c is even, remains below the cap, and both neighbors are prime. The searches give least starts absolutely for these four lengths, since every smaller start's first L centers are below the displayed endpoint. No runs of length five were seen with every center within that cap.

## A limit of any finite wheel, and a clean prime-tuple question

Fix any finite wheel W and length L. For each lap j and sign select a distinct auxiliary prime outside 6W. Write c=3·2^L u with u odd. The 2L possible flanks are (3^(j+1)2^(L−j))u±1 for j=0,...,L−1. Force each flank divisible by its own auxiliary prime. Independently put u=0 mod every prime of W, and choose any allowed odd residue (also coprime to 3 if desired). CRT gives infinitely many u satisfying everything, and taking u large enough makes **every** flank composite. Thus no finite modular wheel plus exact legal signed routing forces even a single twin pair.

In the opposite direction these same 2L linear forms are admissible (restricting u to 1 mod 6 is fine): for p≥5 choose u=0 mod p, and the 2- and 3-conditions are already safe. So the standard linear prime-tuples conjecture would imply arbitrarily long all-prime rail segments with exactly L even centers before the terminal odd center. This is conditional only; the elementary wheel and the least finite runs do not establish an all-size prime result.

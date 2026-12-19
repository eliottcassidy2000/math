# Least predecessor discard on exact fourth-power anchors through 10^72

For each singleton predecessor menu r=1 or 5, among exact {8} anchors W⁴ with 1<W≤10^18 the least predecessor discard is **4095**, attained only at W=8. This minimizer keeps no factor of the predecessor, so every anchor in this range that retains even one eligible prime power needs **strictly more** discard. This sharpens the budget rather than the height of [the short-factor-only replay](https://github.com/eliottcassidy2000/math/blob/c3868ef174c9453590b4e972edb3411c8fd983a6/research/hardy-erdos935-short-factor-exclusion-bounded-discard-10e272.md).

An exact anchor is equivalent to W=a³ b⁵ with b squarefree. Indeed, the allowable positive valuations of W are multiples of 3 or 2 mod 3 starting at 5 (that is, 5,8,11,...); the latter use one b factor. Thus this enumerates each W once. At each root, keep the two odd parts of W−1 and W+1, stripping full powers of primes with valuations in the named predecessor menu. Their remaining product divides the discarded part of W⁴−1, since odd valuations on the two linear factors are inherited separately. Reject whenever their product exceeds 4095. Otherwise check W⁴−1 itself. No omitted prime can qualify: the largest prime to test is floor((W⁴−1)^(1/12)) < 10^6. All arithmetic on W, cofactors and powers in the replay is BigInt.

The anchor enumeration has 1,846,067 roots. For either predecessor menu the short gate passes exactly 8, 27, 32, 64 and 125. On these five roots the direct predecessor test retains only W=8 within the budget. Its predecessor is 4095=3²·5·7·13, with no retained factor. This is a finite result and does not treat the third site or an inexact anchor.

[Node replay](../04-computation/erdos935-exact-anchor-least-predecessor-discard.js).

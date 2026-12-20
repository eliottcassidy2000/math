# The five- and ten-unit Gilbreath lanes share a density up to polylog factors

Let D_5(L) denote the relative prime-parameter density in q≡1 mod 3 at cap q+5, and D_10(L) the density in q≡2 mod 3 at cap q+10, for admissible words of L raw half-gaps. Neither density counts actual prime adjacency.

Define E(L) for a single fixed collar-free chronological phase of the four-gap recurrent word, for example (3,q+4,q+5,4) in the five-unit lane. Under q_10=2q_5 in each odd residue field, the corresponding ten-unit word (6,q_10+8,q_10+10,8) is literally twice the named five-unit word, term by term. Hence their fixed-phase *full* admissibility densities coincide exactly, by the finite CRT. The map also exchanges q≡1 and q≡2 mod 3, while leaving the reduced-residue condition intact. This does not assert that twice a prime is prime: it compares relative counts of reduced residue classes for the two different prime parameters.

The [five-unit collar compiler](https://github.com/eliottcassidy2000/math/blob/1b386e70dd7eafa26f342569f8fb2956333d0ff0/research/gilbreath-five-unit-all-wheel-constant-interval-compiler.md) and [ten-unit graph](https://github.com/eliottcassidy2000/math/blob/8951aac0c6a55252864e4ab8058e796807d2703d/research/littlewood-gilbreath-ten-unit-break-in-other-ternary-lane.md) imply for both lanes, at sufficiently large L,

    E(L) ≤ D_i(L) ≤ E(L−C)

with an absolute integer C. Indeed any long admissible word must contain the recurrent cycle for all but boundedly many sites. The ten-unit old cycle has bounded length by mod 5 and cannot connect to the new one. Reverse the surviving long pure segment if necessary, then discard at most three leading gaps to use the prescribed phase. This is a single common phase across every wheel, not an independent local choice of orientation.

## Price of trimming a bounded number of gaps

At a nonreset wheel p the four-hit phase test is a finite union of interval conditions in the inverse residue, with an O(1) rounding in the required gap. Either using the exact four-hit compiler or projecting its gap threshold on the piecewise-affine circle, a fixed change L→L−C changes the number of admissible residues by O_C(1): in normalized phase each of finitely many endpoints moves O_C(1/p), because the slopes of the pieces are nonzero. The omitted forbidden inverse and the reset affect these counts by at most another constant. By the [explicit phase profile](https://github.com/eliottcassidy2000/math/blob/2bf798d48a13bff8e6f097462ea950bb42149559/research/euclid-gilbreath-inverse-wheel-all-log-orders.md), the count for length L is at least a fixed positive constant times 1+max(0,p−cL) on the active interval p≤L+O(1), c=7/20. Here one uses f(u) comparable to u−c near c and the always permitted reset when the O(1) error is comparable to the main term. Below cL−O_C(1) no factor changes. Thus the difference of log products is bounded by

    O_C(1) + O_C( Σ_(cL<p≤L+O(1)) 1/(1+p−cL) ).

Group distances from cL in intervals [2^j,2^(j+1)). Brun–Titchmarsh (modulus 1, the standard uniform upper bound for prime counts in an interval) bounds the contribution of each nontrivial group by O(1/j); the bounded groups cost O(1). Hence

    0 ≤ log E(L−C)−log E(L) = O_C(log log L),
    log(D_10(L)/D_5(L)) = O(log log L).

The five- and ten-unit densities therefore differ by at most powers of log L, and every coefficient of the full logarithmic expansion agrees. This does not force the finite optimal template masks, individual primes, or actual consecutive-prime runs to agree. For example, the two blocker-five tables already exclude different mod-11 classes because the collars are not obtained by doubling.

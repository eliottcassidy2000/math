# Gilbreath finite-drift walls: an exponent drop from phase separation

The [finite accumulated-drift prime wall](https://github.com/eliottcassidy2000/math/blob/9878f0ac45f55f514328e21c72c58979c74d96bf/research/littlewood-gilbreath-finite-drift-palette-prime-wall.md) assigns one sieving prime per candidate offset. Before that assignment, the oddness of the actual prime marks splits the bank into disjoint phase packets. This applies even when the reference drift is rational rather than integral. It is a marked-residue refinement of the [overlapping Pascal strip](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-overlapping-pascal-hot-runs-prime-logarithmic-cap.md), not a claim that bounded input noise always gives finite drift.

## Phase compression

Let consecutive block indices j carry actual odd primes (p_j=a+jS+e_j), with positive stride S and offsets in a fixed set E of size k. If S is irrational, there are at most k indices: reusing an offset makes a nonzero integer multiple of S equal an integer. More generally, when S=u/v in lowest terms, use the denominator of S/2:
```
h = 2v/gcd(u,2).
```
An offset e_j can occur only at one residue r mod h, because two occurrences imply that (j−j')S equals an even integer. Equivalently, packet r consists of the e with a+rS+e an odd integer. If h>k a consecutive interval has at most k indices. If an interval has at least h indices, every packet is nonempty, and some has at most floor(k/h) offsets.

For any packet r of size l_r, its subsequence (j=r+h t) carries primes of the form (tL+b_e), where L=hS is a positive even integer and the b_e are odd integers. Assign its l_r offsets to distinct odd primes q not dividing L and apply the original simultaneous CRT kill in t. If the prime marks exceed those sieving primes, at most Q−1 consecutive occurrences of this phase survive, where Q is the product of the primes assigned to it. Consequently the entire interval contains at most **hQ−1** successive block boundaries. If E's offsets happen to agree modulo a chosen q, the same q can cover that packet subgroup as in the original lemma.

Taking the smallest packet and the smallest eligible primes gives the unconditional cap **O_k((log(2L))^floor(k/h))**, for marks above those sieving primes; the assumption matters when a prime equals its guard. In particular an **odd integer stride and two offsets** have a logarithmic bound, not a quadratic logarithmic bound, unless both offsets lie in the same parity phase in which case two consecutive prime marks are already impossible. Rational drift of denominator v can likewise have a logarithmic bound when the palette has fewer than twice h members. The reduction comes from an integral phase mark, not an independence assumption.

In the noisy Pascal-band transfer, P is the binary period in gap units. If at least k+1 block boundaries occur, a repeated offset shows that S is the average of intervening actual strides, hence 0<S≤PG when all supported full gaps are ≤G. Also h≤k, so L≤kPG. This replaces the original exponent k by floor(k/h) in every branch with a fixed finite rational drift palette and h identified. It does not constrain the number of occupied drift states for the actual prime array. Conversely the first k+1 marks identify a finite candidate list of drift rationals: S must be a secant slope of the marked primes over a pair of those indices with equal offsets.

## Sharp one-prime two-phase wheel

With S an odd integer, a integral, and two integral offsets of opposite parity, each index has just one candidate. Choose an odd prime q not dividing S. In a period 2q the guard removes exactly one even and one odd index. If e₀,e₁ are the two offsets, the directed difference D between the two removed indices (second minus first, indexed by the offset labels) is the unique odd residue satisfying
```
D = −(e1−e0)/S  (mod q).
```
The sharp wheel-only cap is (2q-1-\min(D,2q-D)) with D represented in 1,…,2q−1. In particular for q=3 the cap is 2 when the offset difference is 0 mod 3, and 4 otherwise. These are upper bounds for actual prime marks exceeding q; sharpness here is about the modular screen, not existence of a prime realization.

This is the same order of operations as the [prime-pinned Mondrian gap comparison](https://github.com/eliottcassidy2000/math/blob/212bfc6e71fdff30309f7cf0c3767e351bc6e216/research/mondrian-24-prime-pinned-gap-frontier.md): read the integrality/parity mark first and then optimize on a surviving packet. It is not a transfer of the Mondrian frontier to unmarked prime gaps.

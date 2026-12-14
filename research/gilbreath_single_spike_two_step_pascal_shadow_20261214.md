# An isolated large gap follows Pascal with a two-row shadow bound

Use the atlas's [marked XOR with a paid sibling](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/gilbreath-hot-rib-deleted-edges.md) and the [centered-prime-spike arithmetic](https://github.com/eliottcassidy2000/math/blob/32d6ff1ba239d8ba44c17b252686ee8c46eca2b6/research/ramanujan_gilbreath_centered_spike_exact_prime_wheel_density.md). In a finite nonnegative tape put a single named height U among heights at most M. If U > 2^(ceil(d/2)+1) M, the exact set of cells above U/2 through depth d is the Pascal mod-two cone of that seed, truncated at the edges. At depth 2k (k>=1), the high cells have lost at most 2^k M and the low cells are at most 2^(k−1)M. At depth 2k+1 (k>=1) the respective bounds are 3*2^(k−1)M and 2^(k−1)M. Hence a full row of the light cone has exactly 2^popcount(t) high cells under the separation hypothesis. No claim that all these patterned tapes occur on primes.

## Why two steps improve the threshold

In an even row t, the predicted high indices all have one column parity, by Lucas. Let L,B be bounds on high losses U−height and low heights. No two high parents are adjacent, so in the next row B does not grow and high losses are at most L+B.

At the second update, consider an adjacent high pair in the odd row. If both came from the same even-row high parent, their difference is the difference of its two low siblings, at most B. If they came from two distinct high parents, those parents are two positions apart and they paid the **same** low sibling, so the low child has height at most L, not L+B. Those exhaust the adjacent cases because high parents in the even row all have one column parity. Thus, after two steps, valid bounds are

    (L,B) -> (L+2B, max(L,B)).

With (0,M) initially this gives (2M,M) at depth two, then doubles every two steps. The stated U ensures at every intermediate row the two bands are separated by U/2, the mixed comparisons really subtract the low height from the high one, and the high indicator is precisely XOR. Finite boundaries only truncate the Pascal rule; every output uses two actual parents. A same-step triangle-inequality estimate that forgets which sibling was shared does not get this two-step bound.

The sufficient contrast grows as sqrt(2)^d rather than the naive 2^d error envelope; optimal growth remains undetermined. A linear contrast is at least needed for a universal assertion: immediately to one side of U place a height M and pad with zeros farther out. The boundary path skips M at every step up to depth d, so with U=dM its final height is zero even though its Pascal coefficient is one. This is a finite spike statement, not a wall bound. A deterministic replay over 2,500 finite integer tapes checked 722,887 cells against the masks and bounds.

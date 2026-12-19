# Best placement of a Gilbreath pulse at every depth

Fix depth d≥2 and run length L≥1. In the minimum-range chamber, the initial d+L consecutive half-gaps have range q≥2 with 3∤q, and all L depth-d outputs are positive multiples of q. For primes above 3, [Littlewood’s mod-3 gate](https://github.com/eliottcassidy2000/math/blob/51a5f2d7f73fb1d7c6b7715fe5cc361c96b64acf/research/littlewood-gilbreath-minimum-range-one-prime-impulse.md) forces one exceptional gap a+e surrounded by copies of a, where e=±q and both gaps are positive. The argument below optimizes its location against the entire prime wheel, not just the first primorial gate. It uses [Hadamard’s centered wheel](https://github.com/eliottcassidy2000/math/blob/1e33533da3131b2b90bfd1bfd9944c1278d01ed0/research/hadamard-gilbreath-saturated-impulse-exact-two-arc-wheel.md) and the [unequal-arm wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/d920b983e0ce80b62b3131d7e6979ae8161706ec/concepts/local-update-global-read/gilbreath-one-pulse-two-plateau-exact-wheel.md).

## Exact optimization

Write W=2^v₂(d+1) and N=d+L+1 (prime positions). There is no placement for L>W. For L≤W the smallest possible longer arm, counted in prime positions, has length

    M* = ceil(N/2)             when d=W−1,
    M* = H+L                   otherwise, H the highest power of two in d.

At each nonsaturated bit pattern d≠W−1 there are exactly two placements attaining M*, related by reversal. These placements are globally optimal at **every a and either sign**: if any location is wheel-admissible at that signed gap, both of these are. The two locations need not produce actual primes at the same start.

**Support calculation.** If the exception is gap j (zero-indexed), its nonzero contributions occur for j−i a submask of d, i=0,…,L−1. The consecutive blocks of submasks have length W and begin at high submasks b divisible by W. Thus j=b+t+L−1 with 0≤t≤W−L, and the two arm lengths are A=b+t+L and N−A. For d=W−1 this allows the integer A closest to N/2. Otherwise write d=H+R+W−1 with R divisible by W and R≤H−W. Without the top bit A≤R+W≤H and N−A≥H+L, with equality only at b=R,t=W−L. With the top bit A≥H+L and equality only at b=H,t=0. These are mirror positions.

**Wheel comparison.** At odd p dividing a the offsets occupy at most two classes. If p does not divide a and p≤max(A,N−A), the longer arithmetic progression fills every class. For max(A,N−A)<p≤N, normalize by 2a and put s=A+e/a mod p in [0,p). The arcs of lengths A,N−A fill the circle iff p−(N−A)≤s≤A, equivalently

    e/a (mod p) ∈ {p−N, p−N+1, …, 0} mod p.

This gate depends only on N and the signed gap, not placement. For p>N there are too few positions to fill the circle, and p=2 never rejects. Thus the necessary and sufficient condition for some placement to pass the whole wheel is: every odd p≤M* divides a, and every other odd p≤N with p∤a avoids the displayed forbidden interval. More precisely, for fixed a,e which pass the common interval gate at all p≤N with p∤a, the permitted placements are exactly those with both arm lengths less than the least odd prime not dividing a. If that prime exceeds N this imposes no further restriction. The ordinary gap 2a is necessarily a multiple of the full primorial through M* for an actual-prime packet starting above N.

## Exacts for q=2

Columns: d, L, M*, primorial floor for 2a, smallest 2a with e=−2, smallest 2a with e=+2.

    8   1    9          210          210          210
    11  4   12         2310         2310         4620
    13  2   10          210         1260          210
    14  1    9          210         1260          210
    15  4   10          210         2310         5460
    15 16   16        30030       750750      2552550
    16  1   17       510510       510510       510510
    19  4   20      9699690      9699690      9699690
    23  8   24    223092870    223092870    223092870
    27  4   20      9699690     29099070      9699690
    29  2   18       510510      2042040      2552550

Replay: scan positive multiples of the displayed floor, divide by two to obtain a, skip a+e≤0, then use the common interval for odd primes p∈(M*,N]. The placement formula was separately checked by enumeration for 2,277 feasible (d,L) with 2≤d<500. Direct residue sets audited the wheel criterion 109,236 times over arm lengths 1…18, odd primes through N+3, every a residue, and e∈{−4,−2,2,4}.

## Boundaries and cross-archive tools

The primorial cutoff applies to actual prime blocks in the specified chamber; reaching a minimum here is only an admissible offset pattern. In particular, the single-cell cliff from d=14 to d=16 is a bit-support phenomenon, not a general growth law for all prime gaps. The [central Pascal read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/central-pascal-read-adjacent-bits-dichotomy.md) suggested separating the highest bit from the low-bit block. The [nested-partition capacity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/nested-partition-minority-run-capacity.md) gives an upper bound before ordering; here one known impulse supplies the exact missing support address. The [affine endpoint clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-gilbreath-actual-primes-quadratic-splitting-clock.md) cautions that an all-wheel choice of an intercept does not supply an actual starting prime. The unrestricted upper bounds, and the cases q divisible by 3 or range exceeding q, are not addressed.

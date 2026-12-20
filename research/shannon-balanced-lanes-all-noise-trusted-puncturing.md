# All-error trusted XOR tradeoff on the full even lane space

**Exact.** Extends [Lagrange's two-error result](https://github.com/eliottcassidy2000/math/blob/9d866169ea91c73f8b7a32144c1bdb10a6f94d93/research/lagrange-balanced-prime-lanes-adaptive-trusted-xor.md) and [Gauss's all-budgets eight-lane calculation](https://github.com/eliottcassidy2000/math/blob/1b2b10f910c04861eb88d45a2d0f8128fab0d9b6/research/gauss-gilbreath-balanced-two-lie-trusted-xor-tradeoff.md).

Let x be any even binary word of length n. Test whether x=0 with at most m distinct raw coordinate reads (no rereads), at most t wrong raw answers, and truthful linear XOR reports. Arbitrary interleaving is allowed for adaptive pools. Write K(s,d) for the maximum dimension of a binary linear code of length s with every nonzero word of weight at least d; the zero subspace is always allowed. Set s=min(m,n−1). The sharp worst-case trusted-pool counts are

    adaptive pools: n−1 − K(s,t+1)
    fixed pools:    n−1 − K(s,2t+1).

In particular reading all n raw sites never saves a trusted pool over reading n−1, even though the all-zero transcript alone sometimes misses this fact.

## Adaptive upper bound: puncture the suspect coordinates

Read a fixed set R of s coordinates first and call its noisy result y. If w=wt(y)>t, reject zero. Otherwise take a linear [s,K(s,t+1),≥t+1] code C. Puncture it on the w suspect positions where y=1 and reinsert zeroes there. The new code C_y has the same dimension, since w<t+1, and each nonzero z in it has dist(y,z)=w+wt(z)≥t+1. No code optimization specific to y is required.

Lift C_y into the even n-space by assigning the parity of its raw restriction to one unqueried coordinate and setting the other unqueried coordinates to zero. Check membership in this subspace using n−1−K(s,t+1) truthful XOR forms. If it passes, only x=0 can be within the raw error budget; if it fails, x≠0. This proves the upper bound for all t. The fixed construction uses the same lift of a code of distance 2t+1. If the trusted syndrome vanishes, the raw balls of zero and every other member of the lifted code are disjoint, so deciding from wt(y)≤t is exact.

## Lower bounds, including the final raw site

On any transcript compatible with zero and at most t lies, the queried trusted forms have a joint kernel on the true even space of dimension at least n−1−r, where r is the number of pools. Every word in this kernel at raw distance ≤t from that transcript would follow the *same* sequence of interleaved queries.

On the all-zero path, if fewer than n raw sites are read, projection of the kernel to these sites is injective and any nonzero image has weight ≥t+1. Code dimension is monotonic in allowed length (pad by zeros). This proves the lower bound when m<n, and when the all-zero path for m=n stops before n. If all n sites were read and t is even, the kernel is an even code of distance ≥t+2. Puncturing one coordinate gives an injective code of length n−1 with distance ≥t+1.

If m=n and t is odd, instead answer zero to all trusted queries and all raw queries except the first raw one, answered 1 at site i. The first raw query must exist unless the all-zero path already uses n−1 trusted forms. Complete the raw transcript on unqueried sites as y=e_i. For any word in the resulting kernel with dist(x,e_i)≤t, the actual queried raw discrepancy is also ≤t, and it follows the same transcript. Hence puncture i: if x_i=1 the remaining weight is already dist(x,e_i)>t. If x_i=0 then the remaining weight is even and its increment by 1 must exceed odd t, so that weight is again ≥t+1. Puncturing is injective by the even constraint. This gives the missing length n−1 code bound on a single-error transcript.

For fixed pools, collision of the raw radius-t balls happens precisely at projected distance ≤2t for zero and a nonzero kernel word. Use projection if m<n. If m=n, evenness upgrades distance ≥2t+1 to ≥2t+2, and puncturing gives the required bound.

## Example: three lies

At n=8 and m=0 through 8 the adaptive row is 7,7,7,7,6,6,5,4,4, and the fixed row is 7,7,7,7,7,7,7,6,6. The distance-four dimensions through length seven are 0,0,0,0,1,1,2,3 (repetition, a shortened three-dimensional simplex code at length six using a two-dimensional subcode, and the simplex code at length seven). For the simple upper bounds on dimension, a k-dimensional code of distance four has 4(2^k−1) total weight among all nonzero words but each coordinate contributes at most 2^(k−1). Length five with dimension two would require two distinct weight-four/five words of mutual distance four, impossible; the total-weight bound also gives 12>10. Distance seven through length seven has dimension one only at length seven.

More generally for n=2^j, j≥2, t=3, the all-zero full-read transcript permits j pools (extended Hamming parity check: all-ones row plus the distinct j-bit labels). But the exact adaptive count is j+1. A length n−1 distance-four code of dimension n−1−j, if it existed, would puncture to a length n−2 distance-three code of that dimension, violating the radius-one disjoint-ball bound 2^(n−1−j)(n−1)≤2^(n−2). Shortening the same extended Hamming code supplies dimension n−2−j. Thus the singleton-transcript penalty occurs at all these widths, not just eight.

Scope: any lane fiber that contains the entire even subspace inherits the lower bounds, and if it is exactly that subspace these are equalities. The [eight-lane balanced consecutive-prime census](https://github.com/eliottcassidy2000/math/blob/c25c1ec738db25554b2d6182246e2257476f1469/research/erdos-gilbreath-balanced-two-panel-rank-residue-saturation.md) is one example. Trusted parity is a stipulated observation, not an efficient implementation from raw primes.

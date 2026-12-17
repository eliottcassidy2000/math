# Pascal plateau extremizers in the original prime-gap addresses

The [positive-endpoint census](https://github.com/eliottcassidy2000/abstract-structures/blob/4c0ae6303f23f42a281e4d012a5dc20c7c03a57c/research/gilbreath-pascal-plateau-endpoint-exact-extremizer-census.md) gives all marked coefficient vectors. Inverting the [two-gap contact chart](https://github.com/eliottcassidy2000/math/blob/82a2facddec9943a218e2fa7e770d83b108a564f/research/littlewood-gilbreath-two-gap-contact-pascal-code-top-shell-counts.md) makes their original *input addresses* much sparser than either shore. It also gives an unconditional small-gap exclusion for genuine two-level prime collars, and a separate edit obstruction for parity-only collars.

## From shores to a single extra input pulse

Take a full lower cube of width N=2^r, budget d+s with d=2^j, 0<s<d, and put u=N/d≥2, t=su, n=N+t. At the plateau endpoint of width n, work over F₂. Every endpoint minimizer has a free bit set F of size log₂ u, chosen among the lowest v₂(t) coordinates. Write J=Σ_(i∈F)2^i for its nonzero address.

In the lower sheet the coefficient vector a has value one exactly on indices avoiding F. The upper belt cancels the lower restriction, which over F₂ is that same vector restricted to [0,t). So the whole vector has a_m=1 exactly when m avoids F. Because n is divisible by 2^v₂(t), reversing the n addresses complements each bit in F. Thus the unreversed left edge l_i=a_(n−1−i) is one exactly when i contains F. Pascal inversion takes the subset-zeta transform of this edge; at physical address k⊇F the sum is 2^|k\F| modulo two, hence it is one only at k=J. This also says directly that the two sides of the inverse must use the same marked addresses; support sizes alone would not give this conclusion.

Here the edge chart is applied after XOR with the maximizing leftmost pulse. Therefore the original two-level collar consists of the high level at **exactly** addresses 0 and J, and the low level at all other addresses. In particular it ends in a constant low-level run of L=n−1−J gaps, with L≥N. The shortest possible such tail is

    L_min = N + (s−2^v₂(s))u + 2^v₂(s)−1,

because the largest J uses the highest log₂ u of the available low bits, yielding J_max=2^v₂(t)−2^v₂(s). The nondegenerate hypothesis u≥2 ensures J>0; otherwise the pulse would coincide with the background pulse.

## Unconditional obstruction for genuine two-level prime gaps

Suppose the collar is a block of consecutive-prime half-gaps literally taking two positive values a<a+b, with the high value exactly at 0,J. Then **every odd prime ℓ≤L+1 divides a**.

To see this, the L low gaps give L+1 primes in arithmetic progression with difference 2a. If ℓ∤a and 2ℓ≤L+1, the progression contains at least two distinct multiples of ℓ, which cannot both be prime. So a is divisible by the product P of all odd primes ≤X=(L+1)/2. Even without a prime distribution theorem, 2P+1>X: any prime divisor of 2P+1 is odd and does not divide P, hence exceeds X. This gives 4a+2≥4P+2> L+1. The first prime of the constant tail comes after J+1≥2 gaps each of size at least 2a, so it exceeds L+1 even if the first prime of the entire collar was small. Now for any odd ℓ≤L+1 not dividing a, the progression contains a multiple of ℓ and none of its primes equals ℓ. This proves the claim including the endpoint and the possible small-prime exception.

For N=64 this requires a≥58,644,190,679,703,485,491,635 (the product of odd primes through 65), so no two-level consecutive-prime collar in this endpoint family can have small gaps. The argument only needs primality of the progression; it does not assume a conjecture about the occurrence of prime tuples.

## What remains true if the data are only parity

A low-level *bit* does not force repeated actual gap size. If a candidate tail contains L positions and we compare all half-gaps to a reference value a, let E count departures from a. For any odd prime ℓ∤a, if the tail primes are all >ℓ, no ℓ−1 consecutive gaps can equal a. Partition the L positions into disjoint blocks of ℓ−1 to get E≥floor(L/(ℓ−1)). In particular, if 3∤a then at least half the positions, rounded down, must differ from a. If a is the least allowed value of that parity, every such departure costs at least two units of actual half-gap size. This is a quantitative obstruction to lifting the parity pattern with a small unsigned budget, not a proof that the prime parity pattern itself is impossible. It leaves arbitrary-height liftability and the prime-2 leading wall open.

Check: the reversal and zeta step was independently replayed on all 1,291 endpoint vectors with 2≤r≤8, every 1≤j<r and 1≤s<d, with no mismatch.

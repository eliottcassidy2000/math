# Odd-prime lifting in a full difference cone retains signed diamonds

[Cauchy's midpoint reconstruction](https://github.com/eliottcassidy2000/math/blob/d936ef8de55c3214aae85d41459f21c69ac88317/research/gilbreath_full_cone_midpoint_binary_lift_actual_primes_20261214.md) becomes a signed wave at odd primes. The low residue trace and higher top row do not determine the higher apex, even for actual consecutive primes. A source can have zero flat Pascal weight and nonzero physical weight.

## Digit rule for every prime, and one sign query per gate

A folded gate has signed difference d=x_R−x_L, so given its parents mod pM its output is one of d,−d mod pM. The low output mod M separates the options unless M|2d. Even if it cannot, there is nothing to read when pM|2d. A sign query is needed exactly when
    
    M divides 2d, but pM does not divide 2d.
    
For odd p, an output at residue zero mod M can therefore need its sign at the next digit; it does not for p=2. Conversely the higher output determines the sign at just these sites. Along *any* chain of successive divisible moduli a fixed nonzero d can need at most one query: the first step after which the modulus ceases to divide 2d. No assumption that the queried signs are free or independently realizable.

For two complete cones A,B agreeing at every row mod M, write E=(A−B)/M mod p cellwise. At each gate write d_A,d_B for their signed differences and σ_A,σ_B for the signs, choosing a tie to match the other sign if possible. Since the unsigned outputs agree mod M, the indicated quotient below is integral:
    
    E_out = σ_A (E_R−E_L) + (σ_A−σ_B)d_B/M   (mod p).
    
This follows by subtracting σ_B d_B from σ_A d_A and adding and subtracting σ_A d_B. The second term is a marked reversal source; it is zero at ties with the stated convention. For p=2 the transport signs disappear and the source reduces to Cauchy's midpoint Rule 90 term. For odd p the coefficient signs and source both matter.

## The exact obstruction to removing the signs

The homogeneous linear rule has matrix D_(t) with row i equal to σ_(t,i) times the two-entry difference stencil (−1,1). A diagonal sign change means multiplying each marked cell coordinate by its own ±1. On a causal diamond the ratio of the two products of directed edge coefficients is σ_(t,i)/σ_(t,i+1); the lower sign and the direction stencils cancel in this ratio. It is unchanged by every diagonal sign change. Two such signed transfers are equivalent under diagonal sign changes **if and only if** all their diamond ratios agree. Necessity is the two-path calculation; sufficiency is constructive: on each gate row the two sign tapes then differ by one common multiplier, which can be absorbed by choosing consecutive whole-row gauges recursively. Flat unsigned-Pascal (with the ordinary left-minus-right stencil) transport is possible precisely when all these diamond ratios are +1.

One can recover the curvature without reading the individual signs: the middle coefficient of a two-step three-input row is minus the lower sign times the sum of the two upper signs. Over odd p it vanishes exactly at a negative diamond; a positive diamond gives ±2. Over p=2 both are zero, so this particular comparison forgets the whole invariant. More generally a source-to-target coefficient is a signed sum of monotone paths. Its integer absolute value equals the unsigned binomial count exactly when every diamond lying on such routes is positive: adjacent route interchanges generate all paths, and a negative diamond supplies two explicitly opposite contributions. These are sign comparisons on the physical transport, not freedom to switch all comparisons independently.

## Actual-prime fixtures with no higher input error

The consecutive blocks starting at **564,703** and **147,607** have half-gap tapes (3,2,24,9,7) and (3,2,6,9,7). Their full prime labels agree mod **18**, so their half-gaps begin equal mod 9. Their entire height traces agree modulo 3 and there is exactly one strict comparison reversal. It is interior: output row 1, column 2 in zero-based coordinates, with signed inputs −15 and 3. The source normalized by M=3 has weight 1 mod 3. The ordinary Pascal coefficient for that source has magnitude binom(3,2)=3, zero mod 3; the actual signed transfer coefficient is −1 mod 3. It correctly gives normalized apex error 2, and the apices are **8 and 2**. A vertex sign change cannot turn a zero coefficient into a nonzero one.

There is also an explicit mod-15 lift at p=5: the blocks starting at **451,097** and **307,577** have prime labels equal mod 30, all cone rows equal mod 3, and apices **13 and 1**. The single interior reversal occupies output row 2 column 2. Its weight is 1 mod 5; its signed transport reaches 4 mod 5, not the flat transport's 2. Further verified fixtures are in the replay. Every prime claim is finite and checked; these are not anchored prime-2 wall windows, a distribution theorem about curvature, or a proof of Gilbreath.

[Replay with exact prime checks](fermat_gilbreath_odd_prime_lift_and_signed_diamond_curvature_20261214_replay.mjs) · [Fixed-interior-gap fixture search](fermat_gilbreath_odd_prime_lift_and_signed_diamond_curvature_20261214_scan.mjs).

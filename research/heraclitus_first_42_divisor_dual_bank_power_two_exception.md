# Two divisor directions and the one extra mark at 42

For a vector x indexed by 1,…,N over any field, retain both labelled incidence banks
```
L_n = sum_{d | n} x_d,        U_n = sum_{n | k, k <= N} x_k .
```
Each bank alone is triangular and invertible, but that does not make their union a one-error code. The union has distance three for every N≥2 **except** the intervals
```
2a <= N < 3a    with a a power of two,
```
where it has distance two. At each exception the sole projective ambiguity of weight two is x proportional to e_a−e_(2a). Reading x_a separately raises the distance to three. At N=1 the two identical reads also need a third copy. Here distance means the fewest changed read values between two distinct inputs; distance three is necessary and sufficient to correct one arbitrary report error. In particular, at **42** the extra mark is **16**, and its opposite incidence address is **32**.

## Why the power of two is forced

Both banks are invertible, so a joint codeword of weight two must have exactly one nonzero entry in each bank. Suppose those entries occur at a in L and b in U. Divisor Möbius inversion shows that the L impulse has support
```
{ a t : t squarefree, 1 <= t <= M=floor(N/a) }.
```
Upper Möbius inversion of the U impulse gives support
```
{ b/t : t divides rad(b) } = { (b/rad(b)) t : t divides rad(b) }.
```
The smallest nonzero input index matches, so a=b/rad(b). Equality of supports then says that **all** squarefree integers at most M are exactly the divisors of rad(b). Therefore rad(b)=P, the product of all primes up to M, and P≤M. If M≥3 this is impossible: P−1>1, and no prime ≤M can divide P−1 because all of them divide P. A prime factor of P−1 would exceed P−1 under the claimed bound. If M=1 both directions can coincide only at N=1. If M=2 then rad(b)=2, b=2a is a power of two, and the actual input is x=e_a−e_(2a) up to scale. Such an a is unique when it exists. Conversely its lower transform is the impulse e_a and upper transform is −e_(2a), since the only new divisor of 2a over a is 2a and the only positive multiples of a in range are a and 2a. A new read of x_a splits that entire low-weight line. Outside the exceptional intervals a prime p in (N/2,N] (Bertrand's postulate) has one lower read and two upper reads, so distance is at most three. That same vector has x_a=0 if there is a repair mark, and still proves the upper bound after repair.

At N=42, 16 lies in the interval [32,48), hence one mark on x_16 repairs all single errors for the complete two-bank code. This does not say a map from arbitrary ambiguous number sightings to the input is recoverable: the divisor labels and the field additions are part of the carrier.

## A different fact at the same cutoff

There are 13 primes and 7 higher prime powers up to 42, hence 20 prime-power addresses. A normalized multiplicative profile on 1,…,42 is precisely determined by those marks and has 21 distinct-prime-product consistency conditions; a completely multiplicative profile has only 13 free prime marks and 28 consistency conditions. These are sharp independent linear equations in additive coordinates, by putting one equation on each composite nonfree coordinate. They certify finitary factor consistency, not factoring search or a polynomial-hierarchy separation.

The 42 here is also Catalan C_5 and the product 2·3·7 in the classical Hurwitz signature, but the coincidence does not derive the divisor result. The active mechanism is dual Möbius inversion leaving exactly one possible sparse line, followed by a single independent mark.

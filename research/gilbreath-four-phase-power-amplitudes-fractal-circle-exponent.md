# A geometric progression of amplitudes has an exact all-order circle law

For A_k={1,4,…,4^(k−1)}, the [common-start circle invariant](https://github.com/eliottcassidy2000/math/blob/6e264a5a403605a1ed18aea0723d7162b973da7b/research/gilbreath-four-phase-common-start-amplitude-circle-exponent.md) is
    δ(A_k)=(1−4^(1−k))/6.
Consequently the four-phase joint primorial exponent is
    α_k=3/(7+2·4^(1−k)).
This recovers 1/3, 2/5, 8/19 and gives 32/75 at four amplitudes. It increases strictly to 3/7, even though any pair costs at most 2/5. The limit is a limit of exponents for finite amplitude sets, not a uniform claim when the number of amplitudes grows with the rail length.

## A single signed carry, repeated

Write x_j=1/2+4^j u modulo one. Their recurrence is x_(j+1)=4x_j+1/2 modulo one. Any containing arc through zero of length δ≤1/6 lifts to an interval [−a,b] with a+b=δ and unique lifts there. In that interval x_(j+1)−4x_j is congruent to 1/2 mod one and lies in [−a−4b,b+4a], so it is either +1/2 or −1/2. Both signs could occur only if a+4b≥1/2 and b+4a≥1/2; adding gives 5δ≥1, contradictory. Reflect if necessary, so the exact real recurrence is x_(j+1)=4x_j−1/2. Iteration backwards from x_(k−1)≥−a gives
    b≥x_0≥(1−4^(1−k))/6−a·4^(1−k).
Adding a gives δ≥(1−4^(1−k))/6. Equality uses a=0 and x_(k−1)=0, with x_j=(1−4^(j+1−k))/6, all on the same side. This defines a valid u via x_0=1/2+u. The reflected orbit is the other minimizer for k≥2, since equality forces the initial unreflected containing arc entirely nonnegative. The case k=1 is immediate.

No odd prime rules out the joint start for this family: modulo p, the nonzero powers of 4 lie among the squares, so {0}∪2A_k has size at most (p+1)/2<p. Each amplitude is prime to 15. Thus the circle exponent theorem applies without an exceptional-prime proviso.

The same invariant for powers of an even base b≥4 is (1−b^(1−k))/(2(b−1)). The fixed point is now 1/(2(b−1)), and both carry signs would require δ≥1/(b+1), still strictly larger. A joint wheel exponent from this extension needs the amplitude and small-prime hypotheses checked separately.

## Structural comparison

The power-four spacing matters because one sign choice must hold throughout a nested itinerary. In [Gilbreath's pair-bit carry test](https://github.com/eliottcassidy2000/math/blob/2b795da1fdbdda9be8cbf20445421011294abd53/research/ramanujan-gilbreath-central-pascal-support-no-adjacent-bits.md), a first adjacent pair forces a persistent common carry. In the [signed Collatz split](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-split-compactification-survivor-boundary.md), first crossing is a marked event rather than just an endpoint. And the [Witt cycle tensor](https://github.com/eliottcassidy2000/math/blob/8a9cd6c18188ed9f545d82288ac1935e9549a4dd/research/rh-witt-tensor-cycle-full-bank-subquadratic-carrier.md) exploits the complementary principle that no wrap fits the visible degree. Here many amplitude views force a wrap of one consistent sign, and the backwards recurrence prices it exactly. The conclusion is wheel admissibility, not actual simultaneous runs of consecutive primes.

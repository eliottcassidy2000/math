# A one-transfer pair survives any prescribed finite wheel

The [genuine finite aliases](https://github.com/eliottcassidy2000/math/blob/9eb047407ad4a5ceca3af96c60ad285118973fd0/research/hadamard-gilbreath-actual-prime-one-transfer-matched-apertures.md) can be built at the pattern level with identical coordinatewise residues for any fixed modulus M. Under the standard prime-tuples conjecture, they are realized by separate genuinely consecutive-prime windows arbitrarily far out. No claim about the wall starting at 2 is implied.

Take L>=3 divisible by 15M; choose z>L+1 with z=2 mod 3 and z=0 mod 5. Let X=z+L+1, Y=z-L+1. Compare the two half-gap words

    (X,Y,z | z-2),     (Y,X,z | z-2).

The raw histogram, fixed last gap z, and next half-gap z-2 agree. The right drivers are (z,L-1,L+1) and (z,L+1,L-1). Their parity and aperture agree, and exactly one two-unit transfer turns either into the other. From next half-gap z-2 the first fold gives 2 in both; the two final folds yield 4 and 0. In ordinary gap units the only moved interior position changes by 4L, a multiple of M.

The union of both five-point patterns, anchored at zero, is

    {0, 2z-2L+2, 2z+2L+2, 4z+4, 6z+4, 8z}.

It is admissible: mod 2 it occupies only 0, mod 3 it occupies only 0 and 1, and mod 5 it occupies only 0, 2 and 4. Any prime at least 7 sees fewer offsets than its modulus. Thus one can choose a common starting class c modulo M avoiding all local zeros, including in both patterns at once. This is independent of conjectures. The two patterns cannot both be consecutive at the same anchor, but the common class does not require that.

For the conditional consecutive realization, work separately with each pattern. For every intervening integer offset d not in that pattern, choose a fresh prime P_d greater than the entire span and not dividing M. Impose anchor = -d mod P_d in addition to anchor = c mod M. The Chinese remainder theorem gives one progression for the anchor. No named prime slot is forced zero by these extra congruences, since the difference of its offset and d is nonzero and has absolute value smaller than P_d. The resulting linear forms for the five named slots are still admissible: primes dividing the new common modulus never kill any form, and elsewhere the anchor variable is unrestricted modulo that prime and the original pattern was admissible. The prime-tuples conjecture makes the five slots prime infinitely often in this progression, and all interlopers are composite for sufficiently large anchors. Carry this out on both patterns. No fixed finite congruence register, even on every coordinate plus the earlier matched reports, would then distinguish the zero versus nonzero append in general. The progression construction does not control prime index modulo 16.

# Delayed doubling: negation-invariant packing is sharp at every height

For an odd prime p with odd doubling order (p−1)/2, delay s=2, and p≡1 mod3, the maximum number of disjoint Schur triples invariant under negation on p^t is exactly
    2 floor((1+p(t−1))/3).
In particular this applies to 3511. Unlike the [immediate-growth index-two case](https://github.com/eliottcassidy2000/abstract-structures/commit/44a160e41d13a37813ea0489c89c1679c626ae03), the sign quotient packs almost completely. Here sign quotient means identify each doubling orbit with its negative. A matching in the quotient lifts to a negation-invariant matching by realizing each Schur triple and its negative; conversely every negation-invariant matching descends this way.

## The two available moves

The bottom level has a single sign class. At every stable level u≥2, reduction to p² is bijective on sign classes, with p addresses represented by 1+pa modulo p², a∈F_p. Indeed ±<2> maps bijectively to the full unit group modulo p, since the unsigned order is (p−1)/2 odd and no lift growth occurs at p². This gives one normalized representative for each address. Triples at equal level include arithmetic progressions of addresses: if a+b=2c mod p then (1+pa)+(1+pb)=2(1+pc) mod p². The factor two stays in the same doubling class. Thus consecutive blocks of three addresses can be tiled, leaving either one or four consecutive vacancies as needed (p≡1 mod3).

More strongly, any two distinct addresses a,b in an upper stable level can absorb **any** one class at the immediately adjacent lower level. For the lower term choose a unit representative W of the specified sign class with leading residue a−b mod p. This is possible since ±<2> projects onto all units mod p. In the upper cyclic group take A≡1+pa mod p² and B=A−pW. Then B≡1+pb mod p², and B+pW=A is the required Schur relation. This works also when the lower level is the bottom level. It uses one actual p-adic height step; a gap of two would collapse the two addresses and cannot be substituted.

## A three-level splice

Tile each stable level leaving one vacancy, except leave four on the top and middle levels. Use the two upper pairs to absorb two of the four vacancies in the middle. Its remaining pair absorbs the one lower vacancy. The lowest level may be the single-class bottom level. All classes in the strip are used uniquely, and every triple has three distinct sign labels. The switch is crucial: two transfers top→middle and one middle→bottom close the count; using height gaps alone cannot do so.

Group the t levels into successive three-level strips from the bottom. If one or two levels remain, leave one address in each by the ordinary within-level tiling. Since each level has 1 or p classes, all 1 mod3, exactly (1+p(t−1)) mod3 sign labels remain. The matching attains the obvious cardinality upper bound. For 3511 one directly checks 2^1755=1 mod 3511², that its order mod 3511 is 1755 and that 2^1755≠1 mod 3511³; to verify the order, test the proper quotients of 1755 by its prime factors 3,5,13. No distribution claim about delayed primes is required.

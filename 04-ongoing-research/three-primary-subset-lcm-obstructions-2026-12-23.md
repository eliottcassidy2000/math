# Three-primary subset-lcm obstructions: complete classification

## Reduced problem

Given a finite list a_j mod n, let E be the lcm of their additive orders. Divide by g=gcd(n,a_1,…,a_m), so E=n/g and the normalized list lives modulo E. A subset sum has order E iff its normalized value is nonzero modulo every prime divisor of E. Thus if E has exactly three distinct prime divisors p,q,r, the question becomes whether a subset of vectors in F_p × F_q × F_r has every coordinate nonzero. Each coordinate is active by definition. Delete vectors zero in all three coordinates (they never affect this test, even if they are not zero modulo E).

## Theorem

Failure is possible exactly in the following two families, up to permutation of primary coordinates.

A. Two support types. All nonzero vectors belong to pq or pr, each type occurs one or two times. Their common p-coordinates are respectively some a and −a, constant within each type. The other coordinates are nonzero, and if a type occurs twice its two private coordinates are additive opposites.

B. All three support types, exactly once each:
(a,b,0), (−a,0,c), (0,−b,−c),
with a,b,c nonzero.

In particular every list with at least five nonzero reduced vectors succeeds, and whenever a successful subset exists, a subset of size at most four succeeds. Neither assertion involves the exponents of the prime powers.

## Proof

Assume no subset of size at most three succeeds. A vector with three active coordinates is already a witness. Suppose a singleton of support p exists. A qr-vector would give a witness immediately. If there were a singleton in q, any pr-vector would give a witness; since r is active, either such a vector or an r-singleton exists (qr is forbidden), and three singletons also give a witness. Likewise no r-singleton exists. Therefore some pq and pr vectors exist. Their pair must fail, forcing their p-entries to cancel; adjoining the p-singleton now gives a witness, contradiction. Hence all nonzero vectors have exactly two active coordinates.

At least two support types are needed to activate all three coordinates. Every pair of different support types must cancel on their shared coordinate. With two types pq,pr this makes the p-coordinates constant a and −a respectively. Two vectors of one type plus any vector of the other type cannot cancel on p (2a−a=a); so their private coordinates must sum to zero. If at least three vectors occur in pq, all pair sums of their q-coordinates vanish, forcing characteristic q=2. Three of those vectors have nonzero q-sum, however; since p is odd, any pr vector produces a four-term full witness (3a−a=2a). Thus if no subset of any size succeeds, a support type cannot have three members, by this four-term test. Likewise pr occurs at most twice. Conversely, whenever both private sums of chosen subsets are nonzero, exactly one vector of each type has been chosen, so the p-sum vanishes.

With three types, their shared-coordinate pair conditions force the displayed pattern. If one type occurs twice, both its common coordinates are fixed. Taking its two copies with either other type forces double its private coordinate to vanish; the two choices force both its prime characteristics to be 2, impossible. So each occurs exactly once, and their triple sums to zero. This proves classification of failure. The same argument proves the witness-size bound: every successful instance has a witness of size at most FOUR, and five nonzero reduced vectors guarantee success. Four is sharp, e.g. in F_3×F_2×F_5 the list (1,1,0) three times and (−1,0,1) once (as residues mod 30 these are 25,25,25,2). Only the sum of all four gives full support.

## Counting reduced obstructions

Let d(q) count unordered opposite pairs of nonzero elements of F_q: d(2)=1, d(q)=(q−1)/2 for odd q. For a fixed common prime p in case A, the counts of unlabeled multisets of type sizes (1,1), (1,2), (2,2) are respectively
(p−1)(q−1)(r−1),
(p−1)[(q−1)d(r)+d(q)(r−1)],
(p−1)d(q)d(r).
Sum over the three choices of common prime. Case B has (p−1)(q−1)(r−1) multisets, because the three support types distinguish the signs and entries. At modulus 30 these counts are 24,32,10,8 (74 total). Zero reduced vectors can be adjoined freely. Lifting from the radical back to prime powers does not change the classification.

Independent computation: enumerated all multisets of size 1–5 of residues mod 30, restricting to those activating all three primes (305,986). All 236 failures including adjoined zero(s) fell into the two exact families; counts by nonzero support-type multiplicities were (1,1):96; (1,2):96; (1,1,1):24; (2,2):20. These are consistent with the counts above multiplied by the allowed numbers of added zeros. Proof is all lengths and all three distinct primes.

## Relations

This is the exact CRT analogue of a marked triangle/pentagon repair: pair cancellation may destroy the full order despite complete projection coverage. The earlier prime-power divisor-board product F=U+S, the 21/63 Zsigmondy missing-factor patterns, and the 1/8 odd multiplication-table distinct signs supply separate ways to view the boundary. The 30 case uses the three-prime wheel {2,3,5}; multiplicity three at the characteristic-two private shore is the precise four-term repair, not an arbitrary analogy with a tetrahedron. No claim of a global Fermat or Collatz proof.

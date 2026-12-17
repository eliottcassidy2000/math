# A fixed square-class receipt for every repeat of a Collatz word

Extend the [signed Collatz-to-square-sum compiler](https://github.com/eliottcassidy2000/math/blob/4bc83ea0762a27ba25fa5ee085078120ca925e3a/research/ramanujan-first-42-collatz-square-sum-word-compiler.md). Use the shortcut with odd move (3n+s)/2, s=±1. Write the affine data of a nonempty parity word w as (An+sB)/D, with A=3^a, D=2^ℓ, and B the nonnegative ordered carry. The order of the itinerary is retained via its unique entry residue mod D, not inferred from square eligibility.

## Exact compression for w repeated m times

Put Q_m=A^m+D^m. The repeated word acts by (A^m n+sB_m)/D^m with B_m=B(A^m−D^m)/(A−D). Here A≠D, and A−D is a unit mod Q_m: any divisor common to A−D and Q_m divides 2D^m, while Q_m is odd and coprime to D. The square-sum compiler therefore becomes the **exact** congruence

    z² ≡ −2sB/(A−D) mod Q_m.

The right side is a fixed rational independent of repeat count, interpreted using its invertible denominator. In particular, the itinerary remains necessary, but the changing large carry no longer needs to be stored for square eligibility. Every root lifts to arbitrarily large positive starts of exactly this itinerary, via n=(D^m z²−sB_m)/Q_m and the unique entry residue condition. For such large starts the endpoints are distinct because A^m≠D^m. This proves edge existence, not descent: on an ascending word the same large starts go up.

For an odd prime power p^e exactly dividing Q_m and B≠0, let v=v_p(B). If v≥e, the residue is zero and both rails pass. If v<e, v must be even and the unit after division by p^v must be a square mod p. Multiplying the rail sign by −1 toggles the verdict precisely when v is even and p≡3 mod 4; when v is odd both fail. This is a fully local named signed test, not a single Jacobi-symbol test. The case B=0 is the zero residue on both rails.

If p divides Q_m, the order of A/D mod p has 2-adic valuation exactly 1+v₂(m), because (A/D)^m=−1 in the cyclic group. Thus p≡1 mod 2^(1+v₂(m)). In particular once 4 divides m, all local primes are 1 mod 8: the two rails have the same verdict, and any factors ±1 and 2 in the fixed rational square-class can be stripped. This does not force the remaining odd square-class to split.

## Complete all-odd classification

For w=1, (A,D,B)=(3,2,1). A block of m consecutive odd steps admits a genuine square-sum edge **if and only if 4 divides m**, on **both** rails when it does. If m is odd, 5 divides 3^m+2^m and neither +2 nor −2 is a square mod 5. If m≡2 mod 4, 13 divides 3^m+2^m and neither sign of 2 is a square mod 13. If 4 divides m, every prime divisor of Q_m is 1 mod 8 by the order calculation, so ±2 is a nonzero square at each; Hensel lifting and CRT give roots modulo Q_m. This is an all-length theorem about edges on a prescribed word, not a stopping-time argument. Examples: m=4 gives Q_m=97; m=8 gives Q_m=6817, but neither prime factorization is needed for the theorem.

For the earlier growing block w=110, (A,D,B)=(9,8,5). Its fixed residue is −10s; when 4 divides m the entire signed problem reduces to whether 5 is a square at every prime divisor of 9^m+8^m (5 is not a factor there). The all-odd proof therefore exposes exactly where a new arithmetic input remains necessary for mixed words.

## The repeated rising block never has a square-sum chord

In fact w=110 has **no** square-sum chord at any repeat count, on either rail. If m is odd, 17 divides 9^m+8^m and both signs of 10 are nonsquares modulo 17. If m≡2 mod4, 29 divides 9^m+8^m (already 9²+8²=5·29) and both signs of 10 are nonsquares modulo 29. In the latter two checks −1 is a square and (10/17)=(10/29)=−1. Finally, if 4 divides m, every prime divisor of Q_m is 1 mod 8, so only the factor 5 matters; Q_m≡2 mod5 gives Jacobi symbol (5/Q_m)=(Q_m/5)=−1. Since 5 is a unit and this symbol is negative, at least one prime-power factor obstructs both rails. This use of the Jacobi symbol is only a one-way exclusion.

Small examples for the opposite all-odd behavior: on the plus rail four odd steps take 47 to 242 and 47+242=17²; on the minus rail they take 33 to 163 and 33+163=14². Both are ascents. The exact difference is between words, not global eventual behavior.

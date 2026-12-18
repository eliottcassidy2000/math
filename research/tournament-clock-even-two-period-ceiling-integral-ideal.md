# At the even density ceiling the full marked ideal is reciprocal

This is the even counterpart to the [odd two-period ideal](https://github.com/eliottcassidy2000/abstract-structures/blob/4d767c8bcda97a48a3085f7c08b90e1afc01b4ee/abstract-concepts/odd-two-period-ceiling-mark-ideal-and-dyadic-depth.md). Use the even equality mark word from [the sharp open-band result](tournament-clock-sharp-half-period-dark-site-deficit.md). Let p≥4 be even, c_j=2−λm_j be p-periodic, x_0=0 and x_1=1, and x_(j+1)=c_jx_j−x_(j−1).

Mark the endpoints of the two length-three gaps 0→3 and p−1→p+2, and of all the length-two gaps between and after them through 2p. Over any commutative coefficient ring the ideal of the prefix marks is exactly
```
(c_j : j mod p outside {0,1,2}; c_0 c_1−1, c_1 c_2−1).
```
The two-gap continuant is its middle coefficient, with all the listed bulk phases appearing exactly once. The three-gap continuant is the product of its two interior coefficients minus one. These block rules give the whole ideal, not just its radical: in the quotient by all marked prefixes the outgoing coordinate at a zero is a unit, by unimodularity, so the block continuant vanishes. Conversely the zero block continuants propagate all prefix marks from the left. At a passing mark bank the outgoing value negates after 2p: the two three-gap multipliers have product c_1 c_0=1, and there are p−3 short gaps each negating. In each gap the unmarked coordinates are units, since in a three-gap the interior coefficient is a unit. Thus repeating the motif adds no equations and no unmarked coordinate can vanish in any nonzero quotient.

## Modulus census and fixed-profile depth

For every integer M≥2 the number of distinct tuples (λ,m_0,…,m_(p−1)) modulo M is exactly φ(M)². Indeed at every odd prime dividing M the common bulk condition forces λ to be a unit. At 2 the reciprocal product forces the special coefficients to be odd, again forcing λ to be a unit. Once λ is a unit, choose the central coefficient c_1 arbitrarily in the unit group; the outer pair is forced to be its inverse and the bulk is fixed. Conversely these equations reconstruct every mass. The three adjacent unit coefficients, with zero elsewhere, have least period p.

For fixed masses write B=m_3 for a bulk mass, L=m_0, C=m_1 and R=m_2.
* At an odd prime ℓ, depth k passes iff B is a unit, all bulk differences m_j−B vanish mod ℓ^k, L=R mod ℓ^k, and 4(B−L)(B−C)−B² vanishes mod ℓ^k. Then λ=2/B is unique.
* At 2, depth one requires an even bulk and three odd special masses. At depth k≥2, B must be 2 mod 4. Write B=2b. All bulk differences and L−R must vanish mod 2^k, and so must (B−L)(B−C)−b². Both parameters satisfying λb=1 mod 2^(k−1) then pass, or neither does: replacing b by b+2^(k−1) in b² does not change the residue mod 2^k. There is no one-digit discount of the odd ceiling, since here an even λ would make the reciprocal products even.

The four-clock profile (m_0,m_1,m_2,m_3)=(1,1+2^s,1,2) passes modulo 2^s but fails modulo 2^(s+1), for every s≥2, with no real pole on this marked motif. The middle defect is detected exactly at its valuation. Direct enumeration of every tuple at p=4 gives counts 1,4,4,16,4,16,36,16,64 for moduli 2,3,4,5,6,8,9,12,16, and in each passing case the outgoing value is −1 modulo the modulus.

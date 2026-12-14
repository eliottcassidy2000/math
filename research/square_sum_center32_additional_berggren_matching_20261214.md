# Three extra affine lanes improve the center-32 matching

For C=32u², gcd(u,6)=1, the integer height lower coefficient is at least **(2912/2309)² when 5 does not divide u** (including center 32), and at least **(21840/17357)² otherwise**, with error O_u(r log(2r)). Both exceed 25/16. These are not sharpness claims.

Start from the [25/16 matching](https://github.com/eliottcassidy2000/math/blob/12c09e1b634b6ae18ddc4912e1dc722294685c8e/research/square_sum_fixed_center_v2_two_residual_matching_20261214.md). It uses two shores of the 3:4 identity: the nonresidual roots divisible by 4, matched to odd roots ≡u mod 3 or 2-mod-4 roots ≡0 mod 3; and a residual path matching inside roots 8B with B odd, in which a source must satisfy B≡u+4 mod 8 and a destination must satisfy B≡−u mod 3. Those counts sum to M/5+O_u(log M) edges through M. It follows that an unused 8B is guaranteed if B avoids both residual classes. The [Berggren tangent card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/dyadic-sign-and-pythagorean-layers.md) suggests looking at other slopes rather than reusing the residual 3:4 paths.

## 39:80 adds two disjoint lanes

Use the triple (39,80,89). For a new source y=8B, define
```
x±=(39B±89u)/10,     z±=(89B±39u)/10.
```
Then x±²+y²−z±²=64u² exactly. Also x±<y for all sufficiently large B. With the plus sign, B≡9u−10 mod 20 makes x+ an odd integer in class −u mod 3. In fact B≡u+2 mod 4, so it cannot be an old residual source. Excluding B≡−u mod 3 costs one third, leaving M/240+O_u(1) edges. With the minus sign, B≡−9u−20 mod 40 makes x− an integer with x−≡2 mod 4 and x−≡u mod 3. Again B≠u+4 mod 8 for odd u. Excluding the same residual destination class leaves M/480+O_u(1) edges, and these source progressions are disjoint from the plus sources if 5∤u: equality of their residues mod 20 would force 5|u. Use only the plus sign when 5|u. The witnesses are integers because the respective divisibilities of the x and z numerators by 10 are equivalent (multiply the x numerator by 9 mod 10).

## 15:112 adds a third lane

Use the triple (15,112,113) and
```
x=(15B−113u)/14,     y=8B,     z=(113B−15u)/14.
```
Again the square difference is 64u² and 0<x<y for large B. Restrict to B≡14+15u mod 28, so x is odd and integral, z is integral, and x≡−u mod 3. Starting at density 1/224 in physical y, keep:
- B not congruent to u+4 mod 8: exactly half survive, since B≡u mod 4 and the progression step is 28.
- B not congruent to −u mod 3: two thirds survive.
- B neither +9u nor −9u mod 5: three fifths survive for 5∤u, four fifths otherwise. This avoids both new 39:80 source lanes.
- B not congruent to 7u mod 13: twelve thirteenths survive. This prevents matching an odd destination already used by the 39:80 plus lane: that lane always has x+≡5u mod 13, whereas the 15:112 destination satisfies x≡2B−9u there.

The independent CRT factors give M·3/3640+O_u(1) further edges if 5∤u and M/910+O_u(1) otherwise. All partner maps within a lane are injective; the odd/even, mod-3, and mod-13 marks ensure no cross-lane destination overlap. New sources are divisible by 8 and all new destinations are odd or 2 mod 4, so no source is a destination. The old path matching is untouched because no new source can be any of its vertices.

Adding the three counts to the old M/5 leaves at most (2309/2912)M+O_u(log M) independent roots if 5∤u, and (17357/21840)M+O_u(log M) otherwise. Use M≤sqrt(H+C) and invert. The proof uses only named affine conflict edges. A replay across eight u values below root cutoff 100,000 checked 163,156 pair identities and endpoint disjointness.

## Both-sign residual update: one coefficient for every u

The [both-sign residual matching](https://github.com/eliottcassidy2000/math/blob/93b33c8315e717059cd3909891ca4138b5456ef0/research/square_sum_residual_two_sign_paths_dyadic_tower_20261214.md) uses M/48 instead of M/80 residual edges. Its occupied vertices are contained in the two source classes B≡4±u mod 8 and the two nonzero classes mod 3 (destinations). Keep only outside sources B≡0 mod 3 and B≠4±u mod 8. The 39:80 plus lane starts in B≡−u mod 4 and runs over both lifts mod 8, so half avoid the sign-source; its density here is 1/(8·20·3·2)=1/960. The 39:80 minus lane is wholly in a sign-source class, so discard it. The 15:112 lane also starts in B≡−u mod 4 and half avoid the sign-source. Now only B≡9u mod 5 must be excluded (the minus lane is absent), and still exclude 7u mod 13 to protect the two odd destinations. Its density is (1/224)·(1/3)·(1/2)·(4/5)·(12/13)=1/1820.

The resulting matching consumes (5/24+1/960+1/1820)M−O_u(sqrt(M)) roots on one edge per deletion, giving the improved lower coefficient **(29120/23007)² for every gcd(u,6)=1**. In particular this is above (24/19)². The proof does not assume that a source belonging to the old path forest can be attached without changing its matching.

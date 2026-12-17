# The last surviving quartic digit forces an antisymmetric terminal pair

Use the [sharp precision theorem](https://github.com/eliottcassidy2000/math/blob/ee85684d0afc6ffca41148ba40d2708932076545/research/gilbreath-opposite-quartic-stencils-sharp-3-adic-precision.md). If primitive opposite alternating stencils with terminal depth k≥2 agree through 3^(3k), then necessarily
```
v₃(c)=v₃(w)=k,      v₃(c+w)=k+1.
```
Thus the last possible near-collision cannot occur with unequal terminal valuations or with a terminal sum deeper than k+1. On those sectors, 3^(3k) already suffices to reject, one digit earlier than the uniform bound.

Here is the marked form of the argument. Write Δ_j=a^j+u^j−b^j−v^j, and suppose 3Δ_j+c^j+w^j≡0 mod 3^(3k) for j=1,…,4. We have v₃(Δ₂)=2k−1 and Δ₃≡(c²−cw+w²)Δ₁ mod 3^(3k−1). The two middle pairs have the same residues as multisets modulo 3. If both are units, the cubic quotient in the linked proof still leaves k−1≥1 digits, giving v₃(Δ₄)=2k−1 and a contradiction. Otherwise label a,b as the matching units, u,v as nonunits. Put r=min(v₃(u),v₃(v)). The quartic and quadratic steps of the linked proof apply with 3k−1 in place of 3k: v₃(u²−v²)=2k−1, r≤k−1, and v₃(a−b)≥min(3k−1,2k−1+2r). Both u,v have valuation r.

If their unit parts oppose, the nonunit cubic has valuation 3r≤3k−3, while the unit cubic and the required value (c²−cw+w²)Δ₁ both have strictly larger valuation. If the unit parts agree, then v₃(u−v)=2k−1−r and the nonunit cubic has valuation 2k+r. The same strict separation rules out r≤k−2. Thus the only surviving case has r=k−1, same unit parts modulo 3, and v₃(u−v)=k. The unit displacement has valuation at least 3k−1, hence v₃(Δ₁)=k. The undivided linear congruence now forces v₃(c+w)=k+1. In particular neither terminal valuation can exceed k.

More explicitly put c=3^k C, w=3^k W, u+v=3^(k−1) S, and u−v=3^k D. The quadratic congruence after division by 3^(2k) gives DS≡−C²−W²≡1 mod 3. Consequently the first nonzero digit of the terminal sum is marked as well: (c+w)/3^(k+1)≡−D≡−S mod 3. This refines the terminal depth into a shared constraint with the two nonunit sites. The sharp witness in the linked note realizes this sector; the conclusion is not an all-height statement about actual prime-block data.

## The marked terminal test is also sufficient

Conversely let c,w be any positive integer terminal offsets with v₃(c)=v₃(w)=k≥2 and v₃(c+w)=k+1. In the 3-adic integers set
```
a=b=1,
D₀=−(c+w)/3,       S₀=−(c²+w²)/(3D₀),
u=(S₀+D₀)/2,      v=(S₀−D₀)/2.
```
The denominator of S₀ causes no problem: v₃(D₀)=k and v₃(S₀)=k−1. The first two residuals vanish exactly. The cubic difference is D₀(3S₀²+D₀²)/4, of valuation 3k−1; the terminal cubic sum (c+w)(c²−cw+w²) has valuation at least 3k+1. The quartic difference is D₀S₀(S₀²+D₀²)/2, of valuation 4k−3, so its contribution after multiplication by 3 is divisible by 3^(3k) for k≥2. The terminal fourth powers are also divisible by that modulus. Therefore these data solve all four congruences.

Taking integer representatives modulo 3^(3k) supplies an integral residue witness. If strict real chambers are wanted, add large multiples of that modulus to the six positive sites while retaining their residue classes (in particular the terminal marks are prescribed modulo that modulus, not as exact real endpoints). Use leading multipliers (1,3,7) and (4,7,8) on the two shapes. Indeed (1,3,7) has gaps (1,2,4) and raw linear moment 1; (4,7,8) has gaps (4,3,1) and raw linear moment −1. The large multipliers force these signs regardless of the chosen representatives. Thus equal terminal depths and exactly one cancellation digit are both necessary and sufficient for a primitive last-precision congruence with the given terminal residue classes.

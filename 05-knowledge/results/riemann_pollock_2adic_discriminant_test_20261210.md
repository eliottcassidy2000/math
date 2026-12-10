# The 2-adic Pollock chart has a nonrecursive discriminant test

For the [five-offset joint moment map and its exact 2-adic charts](https://github.com/eliottcassidy2000/math/commit/fe6ce9ab09be260ebba082bd46b4a97ec24ee0ad), the sole recursively branching primitive case was “exactly four odd offsets, B even and A−2B≡6 mod 8.” It now has this direct test:

- If 4 divides B, accept precisely when 3A−10+2B≡0 mod 16.
- If v₂(B)=1, set Δ=A³−10B². Accept Δ=0. Otherwise write Δ=2^v u with u odd. **Reject exactly when v is odd and u≡3 mod 8.**

The other primitive cases are unchanged. For completeness, a pair (A,B) is in the full image if it meets the following test, or after replacing it by (A/4,B/8) whenever both divisions are integral:
1. A−2B≡1 mod 4; or
2. A−2B≡2 mod 4 and either B is odd or A−2B≡2 mod 8; or
3. the four-odd case above.

The zero pair is accepted. The remaining weighted scaling merely removes a shared factor of 2 from all offsets, and can be run at most min(floor(v₂(A)/2),floor(v₂(B)/3)) times for a nonzero pair. In particular there is no tree search.

## Removing the nested search

Write a for the odd center of a chart of depth d≥2. Its two normalized targets are
`U=(B+10a³)/2^(d−1)`,
`W=[A−10a²+(2/(3a))(B+10a³)]/2^(2d)`.
The chart is regular and lifts whenever U,W are integral and at least one is odd. The only alternatives are infinite descent to the exact four-equal-coordinate locus or eventual rejection. Any odd center may be used at a given depth: the boxes are defined by its residue modulo 2^d. Values and derivatives used below apply to any center in Z_2.

For 4|B, both initial charts a=±1 have U odd. The W integrality condition is 3A−10±2B≡0 mod 16. The two signs are equal modulo 16 in this case, giving the first test.

If v₂(B)=1, take the unique odd c with B=−10c³, which exists by Hensel since the derivative of the cube map at a unit is odd. Put A₀=10c² and D=A−A₀. The entering congruence gives v₂(D)≥3. The numerator of W factors as
`D − [10(a+2c)/(3a)](a−c)²`.
For t=v₂(a−c), the correction term has valuation 2t+1 and its odd part modulo 8 is 1 when t=1 and 5 when t≥2. In fact (a−c)²/2^(2t)≡1 mod 8, and 5(a+2c)/(3a) has the stated residue since c/a≡3 mod 4 when t=1 and c/a≡1 mod 4 when t≥2. Also v₂(B+10a³)=1+t, so U is integral precisely for t≥d−2.

This leaves only three possibilities (take a=c as t=∞):
- **t≥d:** W is odd precisely when v₂(D)=2d. The correction vanishes after division modulo 2, U is even, and every even valuation ≥4 is accepted.
- **t=d−1:** integrality requires v₂(D)=2t+1. The correction has odd part 1 mod 4 in all cases, so W is odd exactly when the odd part of D is 3 mod 4.
- **t=d−2:** U is odd, and W is integral exactly when the valuation of D is 2t+1 and its odd part matches the correction modulo 8 (1 for t=1, 5 for t≥2). The case t=0 is not possible for two odd centers.

Every indicated t is attainable by choosing a=c+2^t. A regular lift from any such chart is an actual witness, whether or not the earlier recursion is run. Conversely, the exact recursion proves that one of these cases occurs for every non-cusp witness. Thus among odd valuations, precisely the odd residue 5 is forbidden at v₂(D)=3, and precisely 1 is forbidden at v₂(D)≥5.

Finally
`Δ = D(3A₀²+3A₀D+D²)`.
The second factor has valuation 2 and odd part 7 mod 8 if v₂(D)=3, or 3 mod 8 if v₂(D)≥4: use A₀/2=5c² and D/2 divisible by 4. In both forbidden cases the resulting odd part of Δ is 3 mod 8. Adding 2 to the valuation preserves parity. The cusp D=0 is realized by (c,c,c,c,−4c).

## Exact finite check

Compared against the original chart recursion with integer centers for the 19,200 pairs with −300≤A≤301, −256≤B≤254 even, and A−2B≡6 mod 8. All agreed. One example at every depth: fixing B=−10 and taking A=10+2^s for s≥4, the pair is attainable exactly when s is even. For odd s the stripped discriminant is 3 mod 8, so no finite, fixed modulus alone can detect every obstruction.

Only the joint local chart is at issue. The scalar projection 3MA+B remains surjective over Z_2, as proved in the original chart note.

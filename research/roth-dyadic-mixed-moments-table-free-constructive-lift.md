# A table-free decoder for mixed dyadic moment packets

This removes the computational seed from [Kaczynski's exact eight-slip decoder](https://github.com/eliottcassidy2000/math/blob/0ef7ddb18c0997c2a017d7a0f8c172e1f9b3801f/research/roth-eight-dyadic-slips-exact-parity-moment-decoder.md). [Euler independently found the low-bit condition](https://github.com/eliottcassidy2000/math/blob/4abbf477aeffec63943adaf1dd99f32b95635f45/research/roth-eight-slip-mixed-moment-three-bit-decoder.md) by exhausting the table's image. Here is a constructive proof, valid for **every packet length n≥6**, with one linear residue lift and no table.

For a target triple (Z,W,U) in ℤ₂³, set
```
 q_* = 5(W−2U−2Z) mod 8.
```
There is a solution with both parities to Σ a_i=Z, Σ a_i²=W, Σ a_i³=U **iff** Z,W,U have the same parity and some 1≤q≤n−1 is congruent to q_* mod 8. In fact one may prescribe any such q as the exact number of odd entries, and get at least three residue classes modulo 4. Thus length eight has the extra exclusion q_*=0. At every length at least nine, common parity is the entire mixed-image condition. These are simultaneous moment equalities in ℤ₂; truncation gives integer slips at any specified finite precision.

## Recover the number of odd entries and build a seed

Necessity uses the single-entry identity a²−2a³−2a ≡−3·1[a odd] mod 8. For sufficiency fix an allowed odd count q. Let b count the entries congruent to 3 mod 4 among the q odd entries and let m count the entries congruent to 2 among the n−q even entries. The base tape uses the four representatives 0,1,2,3 with these multiplicities. Its moments are
```
 Z₀=q+2(m+b),  W₀=q+4m+8b,  U₀=q+8m+26b,
 W₀−2U₀=−q+4(m+b) mod 16.
```
Choose m≡(Z−U)/2 mod 2, b≡(U−q)/2 mod 2, and 4(m+b)≡W−2U+q mod 16. The latter fixes a residue of m+b modulo 4, consistent with the first two parities by the defining congruence for q. The same congruence and common parity imply W≡q+2(Z−U) mod 8, so Z₀≡Z and U₀≡U mod 4, and W₀≡W mod 8.

The choices can always use three classes modulo 4. If either side has length at least five, each prescribed parity offers two interior counts differing by two. If neither side is that long, both lengths are at least two and one is at least three (n≥6). If both lengths are at least three, one side can be fixed at an interior count and the other offers two choices differing by two. If the shorter side has length two and even prescribed parity, vary its count between zero and two while fixing an interior count on the longer side. If its parity is odd, its one allowed count is interior, so vary the longer side instead. This proves existence and a constant-size selection once q is chosen. The six-entry threshold for guaranteeing a three-class seed is sharp: the five-entry target (Z,W,U)=(1,1,1) comes from (0,0,0,0,1), but q=1, b=0 and m=0 or 4 are forced by the same congruences. Every seed then uses exactly two classes.

## Linear lift to mod 32

Adjust one representative in each occupied residue class by adding 4t, leaving the other representatives fixed. For a representative a∈{0,1,2,3}, the changes in (Z/4,W/8,U/4) mean the *differences* of the moments divided by those powers, with moduli (8,4,8). Modulo these moduli the column of the change is t times
```
 a=0: (1,2,0)   a=1: (1,3,7)   a=2: (1,0,4)   a=3: (1,1,7).
```
This is literally linear: the quadratic parts reduce using t²≡t mod 2; all other higher terms drop. For any three classes, the only constraint on an increment (ΔZ/4,ΔW/8,ΔU/4) is that the last two components have the same parity. To see this, use one even column for the total first component and an odd-minus-even column for the third, where it has odd entry. There remains freedom to add (0,2,0) in the product of the three cyclic groups: it is the odd-minus-odd difference when both odd classes are present. Otherwise take the even-minus-even difference, whose third coordinate is 4, and subtract four times an odd-minus-even column to cancel that 4 without changing the middle modulo 4. Our base tape was chosen so that ΔW−2ΔU=0 mod 16, exactly the required parity. This gives a seed mod 32 with three residue classes.

From these three classes select one variable each. The Jacobian determinant in those variables is 6 times their Vandermonde: the pair with equal parity is different mod 4, and the other two differences are units. Its valuation is exactly two. Starting with residuals divisible by 32, solve with the adjugate and iterate: residual precision s≥5 gives a correction divisible by 2^(s−2) and new residual precision at least 2s−4>s. The mod-4 classes stay fixed. This proves the exact 2-adic lift without an enumerated table.

## Consequences and scope

For mixed rectangular requests, fill unspecified bits only where needed (Z and U modulo 4, W modulo 8, and common parity), then apply the formula. If it fails for n=8, every solution must have all entries of one parity, so the original parity peel remains exact. The replay checked equality with the original 7,168 mixed triples mod 32 and independently checked base choices on 187,392 allowed mod-32 triples over packet lengths 8 through 30. None of these finite checks is needed for the proof.

## Parallel first mixed-jet normalization

[Ramanujan’s independent eight-slip construction](https://github.com/eliottcassidy2000/math/blob/8d1f6d898b4f71a982fc66f1572d144ecf5f96fd/research/ramanujan_roth_eight_slip_mixed_moments_table_free_lift_20261215.md) asks for the corresponding normalization of the [actual divided-jet packet](https://github.com/eliottcassidy2000/absolute-shtuka/blob/12bd8726fc0ab9bd4e0a4833a270d8972bcf60fa/sources/fermat-roth-outer-vertical-packets-and-mixed-jet-carry.md). Use the split (a,b)=(1,p−1). At the head [t s^(p−1)](s+t+st)^j contributes only −J_(0,p−1), while above the head [t s^(p−1)](s+t)^j contributes zero mod p. Hence the isolated next move is −J_(0,1)J_(0,p−1)−J_(0,p−1) at the head and −J_(i,1)J_(i,p−1) above it. Opposite signs are the same convention at p=2. On one named coordinate and with the existing terminal unit as denominator, each term is already in the same outer allowance and their linear combination does not increase the cap. This does not lower the p-scaled order of a mixed composition or assert closure on arbitrary rows. The two cases use genuinely different scalar laws.

The result supplies exact named local slips. The analogies with signed Pascal carry banks and other residue overlap tests do not show that the released Roth selector chooses these slips, that the charts transport their height, or any assertion about actual consecutive primes.

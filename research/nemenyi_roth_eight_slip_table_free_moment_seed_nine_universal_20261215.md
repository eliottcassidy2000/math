# A table-free eight-slip seed, and universal mixed-parity lifting from nine slots

Let (Z,W,U) be prescribed 2-adic first, second and third power sums of N marked entries. For N=8, a mixed-parity representation exists **if and only if**
    
    Z ≡ W ≡ U (mod 2),     2(Z+U)−W ≠ 0 (mod 8).

For every N≥9, the common parity condition alone is necessary and sufficient for a mixed representation. Both assertions construct a seed with three distinct residue classes modulo 4. Thus the [eight-slip rectangular decoder](https://github.com/eliottcassidy2000/math/blob/0ef7ddb18c0997c2a017d7a0f8c172e1f9b3801f/research/roth-eight-dyadic-slips-exact-parity-moment-decoder.md) can remove its finite certificate *and* its table-based seed construction. The [three-bit description](https://github.com/eliottcassidy2000/math/blob/4abbf477aeffec63943adaf1dd99f32b95635f45/research/roth-eight-slip-mixed-moment-three-bit-decoder.md) gives the same acceptance condition from counting; the construction below proves sufficiency without that count and applies past eight. Independent table-free eight-slot constructions are [the mod-4 occupancy switch](https://github.com/eliottcassidy2000/math/blob/8d1f6d898b4f71a982fc66f1572d144ecf5f96fd/research/ramanujan_roth_eight_slip_mixed_moments_table_free_lift_20261215.md) and [the three-mark moment chart](https://github.com/eliottcassidy2000/math/blob/3e71256ac4e01b354919a6247a84675b4b271654/research/roth-eight-dyadic-slips-table-free-marked-moment-charts-20261215.md).

## Step 1: choose the occupancy counts

For a packet mod 4 let o be the number of odds, a the number of 2s, and b the number of 3s. The four counts indexed by residue are (N−o−a,o−b,a,b). In addition to parity, the polynomial identity 2(r+r³)−r² = 3 mod 8 for odd r and 0 mod 8 for even r gives the necessary relation

    o ≡ 3[2(Z+U)−W] (mod 8).

For N=8 select its unique o in {1,…,7}, or reject if none. For N≥9 take the representative in {1,…,8}. Let R0=W−2U. For the tuple of plain residues the three low marks needed are

    U_ref ≡ o+2b (mod 4),
    W_ref ≡ o+4a (mod 8),
    W_ref−2U_ref ≡ −o+4(a+b) (mod 16).

So choose

    a ≡ (W−o)/4 (mod 2),
    b ≡ (U−o)/2 (mod 2),
    a+b ≡ (R0+o)/4 (mod 4).

All right-hand sides are integral and the parity prescriptions agree with the prescribed sum. These choices also guarantee Z_ref≡Z mod 4, since twice that congruence is 3o+R0≡2Z mod 8. If max(o,N−o)≥5, choose the other count with the indicated parity (0 or 1 suffices), then choose the longer count in the needed class mod 4 *strictly inside* its interval. Every residue mod 4 occurs inside an interval of that length. The only untreated case is N=8 and o=4. There an odd count among a,b is automatically interior. If both are even choose (2,2) for sum 0 mod 4 and (2,0) for sum 2. In all cases at least three mod-4 classes are occupied.

## Step 2: solve for the mod-32 seed by linear corrections

Starting at the plain residues, add 4k to one entry in each occupied class r. Let K_r count its k (zero for an unoccupied class). In normalized coordinates the increments modulo (8,4,8) are exactly

    δZ/4 = K₀+K₁+K₂+K₃          (mod 8),
    δW/8 = 2K₀+3K₁+K₃          (mod 4),
    δU/4 = 7K₁+4K₂+7K₃          (mod 8).

These follow by expanding the powers of r+4k; the only surviving quadratic terms become linear using k²≡k mod 2. The needed increments have matching parity δW/8≡δU/4 mod 2 by the R0 mark above.

Use one even class and one odd class first to solve the Z and U equations. Their two-by-two matrix modulo 8 has odd determinant (7 or 3). The W equation is then correct modulo 2. If there are two odd classes, increase K₁ and decrease K₃ by one to toggle its last bit without moving Z or U. If there are two even classes instead, increase K₂ by one, decrease K₀ by five, and increase the chosen odd K by four. This also toggles W by two and leaves Z and U unchanged modulo 8. This gives the desired seed modulo 32 using only linear congruences.

## Step 3: lift jointly

Use three variables from the distinct classes. The determinant of their moment derivative matrix is 6 times a Vandermonde; exactly one among the three pair differences has valuation one, giving determinant valuation two. With residual divisible by 2^s, s≥5, invert the derivative over Q₂ to give corrections divisible by 2^(s−2), leaving residual divisible by 2^(2s−4). Thus Newton converges over Z₂ without changing the mod-4 pattern. This is one joint lift of the three moments. For rectangular precision choose any completions of the low bits satisfying the displayed conditions, construct the seed, then truncate the joint lift. If no mixed completion exists for eight slots, reuse the exact same-parity recursion of the original decoder.

As a check, direct occupancy and correction enumeration reached exactly 7,168 triples modulo 32 at N=8 and exactly 8,192 at each of N=9,10,11, without mismatches. None of that enumeration is used in the proof.

The structural threshold is nine *free moment variables*, not necessarily nine shallow slips in the original Roth optimization (whose coefficient ceiling and normalized targets change with the packet size). This is a local moment design, not a claim about released terminal memberships or the global height bound.

## Exact finite fiber size, not just existence

Fix a **labeled** residue pattern with at least three classes. For every precision k≥4, the number of lifts modulo 2^k of any compatible moment transcript modulo 2^k, within this pattern, is exactly

    4 · 2^((N−3)(k−2)).

Here compatible means the four low bits of W−2U, and the two low bits of Z,U, match the plain-residue pattern; these are three normalized coordinate constraints, not a bound on the number of solutions. To see the count, freeze all except three variables in distinct classes. After z_i=r_i+4x_i use normalized output coordinates
    
    (ΔZ/4, ΔU/4, (ΔW−2ΔU)/16).

The last coefficient from one variable is ((r−3r²)/2)x+(1−6r)x²−8x³. So the modulo-2 value matrix differs from the Jacobian matrix only by adding the first row to the last. The Jacobian is invertible modulo two because its determinant is the three-variable moment determinant multiplied by −4³/(4·4·16); the numerator determinant has valuation two for the three marked residues. Therefore the normalized map is bijective at each uniform binary precision: solve mod two and lift one bit at a time. This is also the marked-coset bijection in the [independent three-mark construction](https://github.com/eliottcassidy2000/math/blob/3e71256ac4e01b354919a6247a84675b4b271654/research/roth-eight-dyadic-slips-table-free-marked-moment-charts-20261215.md), in a different coordinate order. The requested raw precision fixes the first two normalized coordinates modulo 2^(k−2), but the last only modulo 2^(k−4). There are four ways to fill its top two bits, for each of the 2^((N−3)(k−2)) arbitrary lifts of the frozen variables. This proves the formula. In particular every nonsingular labeled pattern is uniform across its compatible raw transcripts, despite the nonuniform number of patterns per transcript.

With a prescribed mixed odd count o, multiply this fiber count by the sum of multinomial coefficients N!/[(N−o−a)!(o−b)!a!b!] over the compatible choices (a,b) with at least three occupied residue classes. This counts exactly the nonsingular lifts for that label, not lifts from singular two-class patterns. The [independent prescribed-count proof](https://github.com/eliottcassidy2000/math/blob/f90779e78a343fd982c2b885443341520f17aa12/research/weil_roth_dyadic_moment_mixed_parity_without_table.md) in fact gives existence already for six entries when the mixed odd count is specified and compatible.

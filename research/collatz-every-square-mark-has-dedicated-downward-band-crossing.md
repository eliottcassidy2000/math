# Every ordinary Collatz square mark forces a dedicated downward band crossing

This removes the separation horizon from [Euler's one-band square-mark exclusion](https://github.com/eliottcassidy2000/math/commit/c935d7c9699393e9a40c32571cc00cb59514979e). The old finite test asked whether two nearby marks can stay in-band. One mark already forces a crossing in its two-edge collar, provided the marked source and its predecessor both belong to an ordinary positive odd cycle.

Let m be the number of square-sum odd-to-odd marks in a nontrivial positive cycle. For any dyadic band base, write E_down,E_up for the numbers of downward and upward band-changing edges. Then

    E_down ≥ m,   E_up ≥ m,   E_down+E_up ≥ 2m.

For marked halving exponents a, there is also the strengthened bound

    E_down+E_up ≥ 2m + sum_(marked a≥4) (a−3).

This is a count on actual cyclic paths, not an estimate on the number of marks or an exclusion of a candidate period.

## The missing ternary digit forces the crossing

A marked ordinary edge x→y has even halving exponent a≥2 and even square root t, with x=(2^a t²−1)/(2^a+3). Since x is a ternary unit (it has an odd predecessor), necessarily t is divisible by three. Consider two cases.

- If a≥4, the marked edge itself descends by more than a factor 2^(a−2), since 3+1/x<4. Its dyadic band label drops by at least a−2.
- If a=2, the square equation is 7x+1=4t², so x≡5 mod 9. Let z be the actual preceding odd site and b its halving exponent, so 3z+1=2^b x. From x≡2 mod 3, b is odd. The predecessor z is also a ternary unit in a cycle, so 2^b x is not 1 mod 9. Using x≡5, this excludes b≡1 mod 6. Hence b≥3 and the *preceding* edge z→x descends by more than a factor two.

These downward witness edges are distinct: no two marks are adjacent because an ordinary square mark lands at 1 mod 3, whereas a marked source which has an odd predecessor is 2 mod 3. So their two-edge collars do not overlap. Every rising odd Collatz edge goes up by less than a factor two, hence advances by at most one dyadic band. The sum of all upward band displacements equals the sum of all downward ones on a cycle. The downward witnesses contribute at least one each, and a mark with a≥4 contributes downward displacement ≥a−2. This gives both inequalities.

For a concrete low-exponent collar, 493→185→139 has exponents 3,2 and 185+139=18²; the band of base 139 contains the two marked sites but not 493. More generally choose large even multiples of three t≡±3 mod 7, set x=(4t²−1)/7, y=(3t²+1)/7 and z=(8x−1)/3. The same valuations and ternary units hold and the dyadic base y gives exactly one down-crossing in the collar. This shows why one cannot infer that the *marked edge itself* always changes band.

The method combines [the square-exit local equation](https://github.com/eliottcassidy2000/math/commit/4beb95933332c48ebd373a46af965ae887bd625e), [the named backward residue law](https://github.com/eliottcassidy2000/math/commit/bd9b9fb96fa57c457e785c0269d78fe109d36597), and the [mandatory dyadic crossings](https://github.com/eliottcassidy2000/math/commit/47dfc34c1dbf8b623f5ab38190f01d692077835b). The ternary digit determines which side of the marked edge supplies its height charge; no short mechanical-word truncation is needed.

# A cubic cutoff for terminal moduli in the fixed Type II prefix

The [shared-cofactor cutoff](https://github.com/eliottcassidy2000/math/blob/730ec753e93e27c28f7e54e2e2a6b14a3742f3f8/research/erdos_straus_no_fresh_even_powers_multiple_four_numerator_20261214.md) used m^5 to exclude small-base fresh powers. Combining the exponent of overlap with the [Lucas descent](https://github.com/eliottcassidy2000/math/blob/8568168a06ab1c20cd2e3edf8fb7637ccd780aa/research/erdos_straus_fresh_square_complete_lucas_descent_20261214.md) improves this to m^3 for every m≥4. Above that cutoff, every compatible terminal has a fresh large prime to exponent one, except the numerator-five prime Lucas square lane. This is for the fixed +1 prefix only.

## The descent cares about a square overlap, not a prime

Let D=mY−1=tR² and suppose the shared gcd with the previous moduli is divisible by tR. At a compatible row write Y=rac and a+c=k t R for positive integers r,k. Then
```
a²+c²−(m r t k²−2)ac=−t k².
```
In the corresponding positive solution set take an ordered pair a≤c minimizing the maximum coordinate. The Vieta partner c' has cc'=a²+t k²>0, and minimality forces c'≥a. Both roots are at most a+t k²/a, so m r≤2+4/(t k²). If t k²≥3 this is impossible. If t k²=2, necessarily m=4,r=1,t=2,k=1, but 2R²≠−1 mod 4. The remaining t=k=r=1 implies m≤6; the square congruence excludes 4 and 6, so m=5. Reversing the same descent gives a,c=F_(2i−1), F_(2i+1) and R=L_(2i), as in the cited lane. None of this uses primality of R.

## Apply the descent half as soon as the old exponent permits

For a fresh q^e exactly dividing D, write D=sq^e. Freshness forces s to be the least positive multiplier of q^e giving −1 mod m, so s<m. Assume Y>s, automatic for D>m³. Let j be least with s q^j>m. If e≥2j, the shared prefix gcd is divisible by s q^(e−j): s itself occurs before row Y by invertibility of m mod s; the multiplier for q^(e−j) can be reduced from s q^j to a strictly smaller positive residue mod m and hence occurs earlier too. Now put
```
R=q^floor(e/2),    t=s q^(e mod 2).
```
The exponent of q in tR is ceil(e/2)≤e−j. Thus the preceding square-overlap descent applies even for an odd e. It forces m=5, s=1, e even, and q^(e/2) an even-index Lucas number.

If q≤m, the exception is impossible in this range. For m=5 the only possible small bases are 2 and 3. Even-index Lucas numbers are 2 or 3 modulo 4 (the Lucas pair repeats after six steps modulo 4), excluding powers of 2 with exponent at least two. For a pure power of 3, an even Lucas index divisible by 3 is not required, but its index **must** be 2u with u odd: modulo 3, the Lucas pair has period eight and zeros only at indices 2 and 6. For odd u,
```
v_3(L_(2u)) = 1 + v_3(u).
```
For odd u not divisible by 3, take X=φ² and Z=ψ², so X+Z=3; (X^u+Z^u)/(X+Z) is a rational algebraic integer and reduces modulo 3 in ℤ[φ] to u Z^(u−1), a unit. For extra factors of 3 use L_(3v)=L_v^3−3L_v for even v, which increases the valuation exactly by one when 3 divides L_v. A pure power is therefore at most 3u, while L_(2u)>3u for u>1 by the even-index recurrence (successive terms from L₂=3 grow by a factor greater than two). The only pure power here is L₂=3. But j≥2 for q=2 or 3 with s=1, so e≥2j cannot give that exception.

Consequently every small-base fresh power has e<2j. Put Q=q^j; minimality gives Q≤mq/s. Then
```
D≤s Q²/q≤m² q/s≤m³    for q≤m.
```
A successful terminal must have some fresh prime power, since otherwise a+c would have to be divisible by D while a+c≤ac+1≤Y+1<D. Above m³ all fresh bases are large. The [full cofactor cube exclusion](https://github.com/eliottcassidy2000/math/blob/366457645e503a59fee2e687e96d24e26c2cec73/research/erdos_straus_full_cofactor_overlap_excludes_large_prime_cubes_20261214.md) then limits e to one or two, and a square is precisely the prime even-Lucas lane for m=5. No claim is made that this cutoff is optimal or that infinitely many prime Lucas rows occur.

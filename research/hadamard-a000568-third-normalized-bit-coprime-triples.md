# Third normalized bit of A000568

This continues [the two-bit result](./riemann-a000568-divisor-diagram-low-bits.md) using the [divisor-state diagram](./hadamard-a000568-divisor-memory-dynkin-hecke.md). Let U_n=A000568(n)/2^floor(n/2). The following are equalities modulo 8, with inverse odd denominators understood in Z/8.

* For odd n≥5, U_n = n + 2(n−2) + 4 C(n), where C(n) counts distinct positive odd triples a<b<c summing to n that are pairwise coprime.
* For even n≥8, U_n = sum_{1≤r<n/2, gcd(r,n)=1} r(n−r) + 4 D(n), where D(n)=0 unless 3|n, in which case D(n)=phi(n/3)/2.

Thus the new odd bit is precisely a coprimality triangle, not a primality triangle. The even bit admits just one additional seam, gcd 3. The formulas give the entire three-bit suffix without summing the general odd partitions.

Proof. A profile with c cycles and multiplicities m_r has contribution after normalization with 2-adic valuation

    (n-c)/2 + binom(c,2) - floor(n/2)
    + sum_{i<j}(gcd(r_i,r_j)-1) - sum_r v2(m_r!).

The last sum is at most c−1. Odd c≥5 and even c≥6 therefore vanish modulo 8. For odd c=1 the contribution is 1/n. For c=3 the baseline valuation is 2 before repeated lengths. If any pair has gcd>1, its excess is at least 2, and the multiplicity rebate is at most 1, sufficient to vanish. With gcds all 1, the only repeat is (1,1,n−2), contributing 2/(n−2). Every remaining pairwise coprime triple contributes 4 modulo 8. Every odd number is its own inverse mod 8.

For even c=4 the baseline is 4. A multiplicity rebate of at most 1 suffices to vanish. A rebate of at least 2 requires two duplicate pairs or four equal lengths. At n≥8 some repeated length is >1, hence at least 3. Its excess of at least 2 restores valuation at least 3 even after the rebate. For c=2 with unequal lengths the gcd contributes valuation gcd−1, leaving only gcd 1 and 3. Equal lengths r≥5 have valuation r−2≥3. Gcd 1 contributes the inverse of r(n−r), equal to the same product mod 8. Gcd 3 contributes 4 per unordered reduced coprime pair summing to n/3, of which there are phi(n/3)/2. This proves the formulas.

This was independently replayed against the full odd-profile Burnside sum at every eligible n through 55. Pairs (n,U_n mod 8):

5:3, 7:1, 8:6, 9:3, 10:6, 11:1, 12:2, 13:7, 14:3, 15:5, 16:4, 17:3, 18:3, 19:1, 20:4, 21:3, 22:1, 23:1, 24:4, 25:7, 26:2, 27:5, 28:2, 29:7, 30:4, 31:1, 32:0, 33:3, 34:0, 35:1, 36:2, 37:7, 38:5, 39:1, 40:0, 41:3, 42:2, 43:1, 44:6, 45:3, 46:3, 47:1, 48:0, 49:7, 50:6, 51:1, 52:4, 53:3, 54:1, 55:1.

## Even n: eliminate the pair sum entirely

Put F=phi(n)/2, and retain D from above. If 4|n, then U_n ≡ (n−1)F+4D mod 8. If n=2m with m odd, then U_n ≡ n P/2−F+4D mod 8, where P=product_{odd primes p|m}(1−chi_4(p)) and chi_4 is the quadratic character mod 4. In particular P=0 if any prime factor is 1 mod 4, and otherwise P=2^omega(m). Thus on the even rail three bits are read entirely from prime factors.

Indeed, r(n−r) ≡ nr−1 mod 8. If 4|n, nr≡n for odd r. Otherwise the representative range consists of odd r<m coprime to m. The sum of these r is, by Möbius inversion,
   
    S = sum_{d|m} mu(d)d ((m/d−1)/2)^2.

Modulo 4, each squared factor is 1 if m/d≡3 mod 4 and 0 otherwise, and d may be replaced by chi_4(d). Expanding the indicator gives S ≡ (sum_{d|m} mu(d)chi_4(d) − chi_4(m) sum_{d|m}mu(d))/2 = P/2 mod 4. The indicator expansion is performed over integers before reducing (not division by 2 in Z/4). As n is even, this determines nS mod 8. The factor-only formula was checked against the independent replay listed above.

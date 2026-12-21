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

## Fourth normalized bit at every even order

For even n≥8, let C_t count the integers r with 1≤r<n/2, gcd(r,n)=1 and r≡t mod 16 (t odd). Define epsilon=3 if 4|n and 1 otherwise. Then
     
    U_n ≡ sum_{t odd mod 16} C_t / [t(n−t)]
          + 4 epsilon D(n) + 8(phi(n−2)/2 + [n=10])   (mod 16).

These eight residue counts are expressible without enumerating cycle types or r. Set L=n/2−1 and, for each odd squarefree d dividing n, let b_d be the least positive CRT solution of r≡t mod16, r≡0 mod d. Then C_t=sum_{d odd|n} mu(d) floor((L+16d−b_d)/(16d)).

Proof. Even c≥6 still vanishes modulo 16. For two cycles, gcd=1 contributes the inverse shown, gcd=3 the term 4 epsilon per reduced pair (r(n−r)≡epsilon mod 4). Larger gcds vanish unless the cycle pair is (5,5), which gives 8 at n=10. For four cycles, the baseline is 4. With no repeats the term vanishes, and with any repeated length >1 the extra gcd cost kills its rebate (the exception of four identical lengths still vanishes since it has six identical pairs). With repeats only at length 1, the surviving profiles are (1,1,a,b) with odd 1<a<b, a+b=n−2, gcd(a,b)=1, or (1,1,1,n−3). The latter corresponds to the missing pair (1,n−3). Each contributes exactly 8 modulo 16. Together this is 8 phi(n−2)/2. The equation for C_t is inclusion–exclusion on the marked residue class.

Full Burnside cross-check, n:U_n mod 16 through 62:

8:14, 10:14, 12:10, 14:11, 16:4, 18:11, 20:12, 22:9, 24:12, 26:2, 28:2, 30:4, 32:8, 34:8, 36:2, 38:5, 40:0, 42:10, 44:6, 46:3, 48:0, 50:14, 52:12, 54:1, 56:12, 58:10, 60:8, 62:15.

## Fourth normalized bit at every odd order n≥5

Let C(n) be the same distinct pairwise coprime odd triple census as above and let epsilon_n=1 for n≡3 mod 4, 3 for n≡1 mod 4. Then

    U_n ≡ 1/n + 2/(n−2) + 4 epsilon_n C(n)
          + 8 [n≥7 and 3 does not divide n] (mod 16).

Five or more cycles still vanish. For three distinct lengths any nontrivial gcd spends the extra two bits and the whole profile vanishes modulo 16. The product of a pairwise coprime triple is ε_n mod 4 because the parity of the number of entries that are 3 mod 4 follows from their sum. Repeating 1 gives the displayed term 2/(n−2). Repeating 3 gives exactly one additional term of valuation three, namely (3,3,n−6) when n−6 is positive and coprime to 3. Larger repeated lengths and (3,3,3) vanish. Thus the odd fourth normalized bit is still the same triangle statistic, now modulo 4, plus the one marked triple seam.

Full Burnside cross-check, n:U_n mod 16 through 61:

5:3, 7:9, 9:3, 11:1, 13:15, 15:5, 17:11, 19:1, 21:11, 23:1, 25:7, 27:13, 29:15, 31:1, 33:3, 35:1, 37:7, 39:9, 41:11, 43:1, 45:3, 47:1, 49:7, 51:9, 53:3, 55:1, 57:3, 59:5, 61:7.

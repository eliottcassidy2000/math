# Narcissistic radix counts, and what their root sieve does (and does not) transfer to twins

The requested list is a list of **counts by radix**, not a list of decimal Armstrong numbers. [Dik Winter's computation](https://deimel.org/rec_math/dik2.htm) and [the existing radix/tournament session](https://github.com/eliottcassidy2000/math/blob/553dd1014cab558bf86b8a072a21570b11cf13b1/05-knowledge/results/radix_carry_moments_and_tournament_orbit_dictionary_20261205/README.md) give the historical context. The exact useful piece is the two-digit subproblem: it has an unconditional divisor average which can be compared to the marked-root stage of the twin reductions.

## Gaussian factorization before any averaging

A two-digit fixed point in base b has digits a,d satisfying
```
ab+d=a²+d²,   1<=a<b,   0<=d<b,
(2a-b)²+(2d-1)²=b²+1.
```
Thus reflection a -> b-a is a literal symmetry. The square-sum representation count gives exactly tau(b²+1)-2 two-digit fixed points. Indeed every odd prime dividing b²+1 is 1 mod 4. If b is even, the representations of b²+1 have exactly one even coordinate, so selecting even x=2a-b and positive y=2d-1 picks one quarter of the 4 tau(b²+1) signed ordered representations. If b is odd, both coordinates are odd and the factor 2 occurs exactly once in b²+1, so selecting positive y picks half of the 2 tau(b²+1) signed ordered representations. In either case discard x=±b,y=1; the others satisfy the digit bounds (base 2 directly has none).

For b=2,...,16 the resulting counts by base are
```
0,2,0,2,0,4,2,2,0,2,2,6,0,2,0.
```
This subproblem explains every two-digit count, not the higher-digit census.

## The unconditional average, split by parity

Let rho(q) count roots of x²+1 modulo q. For odd prime powers it equals 2 at primes 1 mod 4 and 0 at primes 3 mod 4; rho(2)=1 and rho(2^j)=0 for j>=2. Its Dirichlet series is zeta(s)L(s,chi_4)/zeta(2s). Writing c=L(1,chi_4)/zeta(2)=3/(2*pi), the elementary divisor hyperbola on zeta(s)L(s,chi_4), followed by the square-Möbius convolution, gives
```
sum_{q<=B} rho(q) = cB + O(sqrt(B) log B),
sum_{q<=B} rho(q)/q = c log B + O(1).
```
For completeness, the first convolution has summatory function L(1,chi_4)B+O(sqrt(B)) by splitting at sqrt(B) and using bounded partial sums of chi_4; summing its error over square denominators costs O(sqrt(B) log B). Restricting q to odd q divides the leading c by the Euler factor 1+1/2.

Since b²+1 lies strictly between b² and (b+1)², pairing divisors gives tau(b²+1)=2 sum_{q<=b} 1_(q|b²+1). For each q the start interval q<=b<=B has (B/q-1)rho(q)+O(rho(q)) such values. For odd q half the count belongs to each base parity, with the same error. For even q all roots have odd base. Consequently, with T(b) the two-digit count,
```
sum_{2<=b<=B, b even} T(b) = (1/pi) B log B + O(B)
sum_{2<=b<=B, b odd}  T(b) = (2/pi) B log B + O(B).
```
The combined 3/pi constant recovers the quadratic divisor average; see [Hooley's quadratic-divisor work](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/5961-11511_2006_Article_BF02391856.pdf). Here the split is for the numeral-count statistic. The mean among odd bases is twice that among even bases; no corresponding parity law for all digit lengths is asserted.

## A named shift obstruction, not just matching numerals

Put F(b)=b²+1 and E=F(b+h)-F(b). Then
```
4h²F(b) - E² + 2h²E = h²(h²+4).
```
So a prime occurring in both marked polynomials must divide h or h²+4. At h=2 the gcd is exactly 1 for even b and exactly 2 for odd b: an odd common divisor would divide 4(b+1) and then divide 2. For h=4 the odd overlap can only be 5 (once in the gcd); for h=8 it can only be 17. Thus prime ownership is a concrete local rule tied to the *named shift*, not the total number of digits or representations.

This is the honest connection to the [twin marked-root/quotient-energy reduction](https://github.com/eliottcassidy2000/math/blob/7d99825ad774fed886b1a72c696158c46971b2a7/research/hardy-twin-chowla-fixed-cut-four-mobius-dispersion.md). On the digit side, once the CRT root packet is fixed, the payload is an unsigned divisor indicator; summing over a residue class has an O(1) endpoint error. On the twin side the payload after marking the roots still includes signed quotient terms, e.g. mu(n/u)mu((n+2)/v). CRT only addresses those terms; it does not cancel them. The transfer is a diagnostic: isolate the root ownership and test the signed payload separately. Finite digit histograms, even perfectly reconstructed, supply neither this cancellation nor the actual four-prime rectangle estimate.


## A true shifted correlation in the unsigned comparison model

Let T_Y(b)=sum_{q<=Y} 1_(q divides b²+1), the truncated Gaussian divisor register. The shared-root law above gives an unconditional counterpart of the parallel-twin shift calculation:
```
sum_{2<=b<=X} T_Y(b) T_Y(b+2)
 = [5/(2*pi²) · product_{p ≡ 1 (mod 4)} (1-4/(p+1)²)] X(log Y)²
   + O(X log(2Y)+Y²),     2<=Y<=X.
```
This is asymptotic, for example, when Y tends to infinity and Y<=sqrt(X). It is about truncated divisors, not about primality of the quadratic values.

Proof: write the two divisors as 2^i d and 2^j e with d,e odd. Nonzero root packets require i,j in {0,1} and (d,e)=1. For each admissible pair CRT gives rho(d)rho(e) classes modulo 2^max(i,j)de; each class costs O(1) endpoint error. Summing errors costs O(Y²) by the bound for sum rho above. Summing the four powers of 2 gives the factor 1+1/2+1/2+1/2=5/2. The cutoffs Y/2 when a power of 2 is picked change the log-square term only by O(log(2Y)).

For the odd parts, the independent one-variable harmonic residue is 1/pi. The coprimality correction to their two-variable Dirichlet series has a local factor at p=1 mod 4 equal to
```
1 - 4*p^(-s-t)/[(1+p^(-s))(1+p^(-t))],
```
because no term can use p in both divisors. At s=t=1 this gives 1-4/(p+1)². The correction has an absolutely convergent double coefficient series in a neighborhood of (1,1), including arbitrary fixed logarithmic moments of the coefficients there. Convolving it with the two odd root harmonic sums, each (1/pi) log Y+O(1), proves the log-square main term and its O(log(2Y)) error. In the even-b subfamily only i=j=0 survives, with half the odd-modulus classes; in the odd-b subfamily all four selections survive with half their odd-modulus classes. Thus their leading weights are 1/2 and 2 respectively, a fourfold split for the paired statistic.

This controls a complete nontrivial two-mark correlation in the digit-side surrogate. Its transferable part is the local compatibility calculation and the two-variable coprimality factor. The first step that does not transfer is the O(1) per labeled class discrepancy for a *signed* quotient weight: that is exactly the arithmetic gain the twin bound still needs.

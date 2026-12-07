# Pell return filters on Ramanujan's missing divisor record

2026-12-07. Extends [the decimal norm and CM unit return](../ramanujan_decimal_pell_trace_20261207/README.md), [the nonlinear divisor record phase](../prime19_record_phase_20261205/README.md), and [the distinct Fibonacci fingerprint](../ramanujan_omission_pisano_19_20261204/README.md). The ordinary record and its generalized divisor-sum phase are inherited; the Pell period and filtered record phase are new calculations and deductions.

Let s0=sqrt(10), L=19+6s0=(3+s0)^2, and a=32+10s0. Define the integer content c(k)=gcd of the two coefficients of (L^k-1)a for k>=1. Denote the periods of multiplication by L and of the actual state a modulo d by B(d) and P(d). All periods are periods of invertible operations (L has norm 1).

## 1. A general return-filtered divisor sum

For any host n, weight s>=0 and return time k>=1 define
    R(n;s,k)=sum_(d|n, P(d)|k) d^(-s).
Then R(n;s,k)=Z_s(gcd(n,c(k))) with Z_s(n)=sum_(d|n)d^(-s). Thus a strict record in host size must return on the entire host: otherwise the strictly smaller gcd host has exactly the same score. When a host fully returns, its eligible competitors are exactly the divisors of c(k) below it, since every earlier host truncates to its gcd. This works for any integral automorphism and marked integral state. CRT supplies P(uv)=lcm(P(u),P(v)) for coprime u,v. A period-resolved divisor inventory uses the semiring basis e_i e_j=e_lcm(i,j), with local factors sum_(j=0..v_p(n)) p^(-sj) e_P(p^j). It retains first return, multiplicity, weighted mass, and least address without identifying them.

## 2. The actual decimal state is faster than the operator

Ramanujan's omitted record N=293318625600 is 2^6*3^4*5^2*7^2*11*13*17*19, with 5040 divisors. From smallest positive exponent to the listed maximum, the exact local table is

| Prime | B, operator | P, decimal state |
|---|---|---|
|2|1,2,4,8,16,32|1,1,2,2,4,8|
|3|1,3,9,27|1,3,9,27|
|5|10,50|10,50|
|7|8,56|8,56|
|11|12|12|
|13|3|3|
|17|18|18|
|19|4|4|
|23 (nearby records)|24|24|

Then B(N)=151200 (also the inherited Fibonacci Pisano period here), P(N)=37800. The least divisor of N with the full decimal period is 81*25*49=99225; exactly 112 divisors have that period. The least divisor with the full operator period is 64*81*25*49=6350400, with 16 divisors in that full-period fiber. The Fibonacci minimum is instead 64*81*25*13=1684800; it can source the factor 7 from 13. The two operator totals agreeing at N do not imply the same least modulus. At time 5040 only 2688 of the 5040 divisors return on a. The gcd host at that time is N/15=19554575040.

All entries have two elementary checks: modular recurrence (x,y)->(19x+60y,6x+19y) until the starting state returns, and modular powering at the claimed order and at its divisions by prime factors. At p not dividing 24, a is a unit, so B=P. Multiplication by a has matrix [[32,100],[10,32]] and Smith factors (2,12). For any integer vector of coefficient-content valuation t at p, its product has valuation between t+v_p(2) and t+v_p(12), proving a general local bound on the loss under marking. Here at 2 the coefficient valuations of L-1 and L^2-1 are 1,2, and those of (L-1)a and (L^2-1)a are 2,4. Subsequent squaring adds one valuation because L^(2^j)+1 is 2 times a unit for j>=1; an odd exponent does not change the valuation at these stages. At 3 no period is lost: (L-1)/3 reduces to a unit, and a is not the zero vector mod 3.

## 3. The exact joint record region

Let s_N=0.5257487442... be the threshold of [the inherited generalized divisor record](../prime19_record_phase_20261205/README.md). Then
    N is a strict R(-;s,k) record  iff  37800 divides k and 0<=s<s_N.
If the clock does not return on N, the gcd host ties it. If it returns and s<s_N, even the unfiltered score of any smaller rival loses. If it returns and s>=s_N, the same smaller rival M=160626866400 that killed the unfiltered phase also returns in full: P(M)=1800 divides 37800. So timing cannot rescue N's superabundance. In particular the first actual return-record time at s=0 is 37800, and at s=1 there is no record time.

At any full-return time the higher and lower adjacent ordinary records also return in full (periods 1800 and 5400). Hence the same geometric-mean inequalities that barred every size price in the inherited record phase still bar every size price there. An incomplete return already loses to the gcd host at each strictly positive size price. No claim that the incomplete state cannot tie at zero price.

## 4. The redundant 19-layer

In the real quadratic ring, L^2-38L+1=0. Modulo 19, L^2=-1 and the order is exactly four. In fact 19 is the only odd prime with B(p)=4: the only order-two element of SL(2,F_p) is -I, then the same identity forces p|38. Also L^4-1=(L^2-1)*38L has coefficient valuation exactly one at 19, so B(19^e)=P(19^e)=4*19^(e-1).

At N, deleting the single 19 does not shorten either maximal period. But it removes half the ordinary divisors and changes the count/abundance phase. The exact filter is
    R(N;s,k)=R(N/19;s,k)*(1+19^(-s)*[4 divides k]).
This separates availability of addresses from the clock cost of opening the prime layer. The count gain at a time that opens it is 2, and the abundance gain is only 20/19.

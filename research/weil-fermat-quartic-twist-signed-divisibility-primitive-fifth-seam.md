# Fermat-prime quartic twists: two signed strong-divisibility rails and a unique fifth-prime seam

2026-12-22. This is a conditional structural theorem for every candidate Fermat prime and an unconditional integer theorem for its formal twist orders. It does NOT prove that exactly five Fermat primes exist.

## Four elliptic orders

Put n>=2, X=2^(2^(n-1)), p=F_n=X^2+1. If p is prime, let E_c:y^2=x^3-cx, where c runs through the four quartic residue classes of F_p^*. By Denomme–Savin, [Elliptic curve primality tests for Fermat and related primes](https://www.math.utah.edu/~savin/fermat_jnt.pdf), Corollary 3 and Proposition 4, E_1 has Frobenius trace 2 and E_1(F_p) is the Gaussian module Z[i]/(1+i)^(2^n). Its Frobenius can be written 1+iX after choosing the sign of i. For E_c over the algebraic closure, scaling by u^2,u^3 with u^4=c identifies it with E_1, while Frobenius acquires the quartic unit u^(p-1). The four Frobenius associates are therefore ±(1+iX), ±i(1+iX).

For each associate gamma, the rational points are the kernel of gamma-1, hence Z[i]/(gamma-1) as a Gaussian module. Indeed gamma-1 is separable (the derivative of Frobenius is zero); for each Gaussian prime factor lambda, its kernel has cardinality N(lambda), so the PID decomposition can have only one lambda-primary summand. The Smith invariants of multiplication by a+bi are gcd(a,b), (a^2+b^2)/gcd(a,b). The four additive group types are:
- untwisted: C_X x C_X;
- quadratic twist: C_2 x C_(2A), A=2^(2(2^(n-1)-1))+1=X^2/4+1;
- two nonquadratic quartic twists: cyclic C_(2B_+) and C_(2B_-), B_±=2^(2^n-1) ± 2^(2^(n-1))+1=(X^2±2X+2)/2.

Only the unordered labels of the last two depend on the chosen i. All the A,B values are odd. Exact direct point counts, not assuming a particular quartic-character labeling, at the three actual p=17,257,65537 respectively give (16,20,26,10), (256,290,226,260), (65536,66050,65026,65540).

## Signed strong divisibility

For a positive odd r define b_r^ε=2^r+ε 2^((r+1)/2)+1, ε=±1. These are the classical Aurifeuilian factors of 2^(2r)+1 (see [Peter Stevenhagen, On Aurifeuillian factorizations](https://www.researchgate.net/profile/Peter-Stevenhagen/publication/250752371_On_Aurifeuillian_factorizations/links/5e1a36bd4585159aa4c8b8df/On-Aurifeuillian-factorizations.pdf); the primitive-factor literature predates this note). Define χ(k)=(2/k)=(-1)^((k²-1)/8) for k odd and a_r^σ=b_r^(σχ(r)). Then for all positive odd r,s,

gcd(a_r^σ,a_s^τ) = a_gcd(r,s)^σ if σ=τ; 1 otherwise.

Proof: b_r^+ b_r^-=2^(2r)+1, and the two odd factors are coprime since their difference is a power of two. If an odd prime l divides 2^(2d)+1, then t=2^d satisfies t²=-1 mod l. Write w=2^((d+1)/2), so (t+1)^2=w². For any odd k, the ratio (t^k+1)/(w t^((k-1)/2)) equals χ(k)(t+1)/w, by the four cases k=1,3,5,7 mod8. Thus a prime in a_d^σ appears in a_(kd)^σ, never the opposite rail. Since gcd(2^(2r)+1,2^(2s)+1)=2^(2gcd(r,s))+1 for odd r,s, the split into coprime factors assigns every common prime power to its corrected rail exactly. This proves the full integer gcd statement, including valuations.

Let r_n=2^n−1 and C_n^σ=a_(r_n)^σ. Since gcd(r_n,r_m)=r_gcd(n,m), the C^+ and C^- are two mutually coprime strong-divisibility sequences indexed directly by the Fermat rung n, with exact gcd C_gcd(n,m)^σ within a rail. The quadratic twist's odd part is C_(n-1)^+C_(n-1)^-, while the unordered two quartic odd parts are C_n^+,C_n^-.

## Primitive divisors on both rails

There is an elementary proof for this special base of the two-sided primitive divisor assertion (a known general Aurifeuilian phenomenon). Every odd r>=7 has a prime of exact order ord_l(2)=4r in EACH a_r rail. Exceptions are exactly the + rail at r=1 (has 5, primitive there, so actually + succeeds and - fails), and + rail at r=3,5; at r=3 the other rail has 13, at r=5 it has 41.

For clarity define P_r^σ=prod_{d|r}(a_d^σ)^mu(r/d). If l divides either rail, its minimal index f=ord_l(2)/4 is odd, and the same rail contains it precisely at multiples of f. By LTE its valuation is v_l(2^(2f)+1)+v_l(r/f). Möbius inversion shows that the only imprimitive prime l possibly dividing P_r^σ has r=f*l^j, j>=1, and appears to exponent exactly one. Since f divides (l-1)/4, such l must be the largest prime divisor of r; all other P_r^σ primes have exact order 4r. The formula also proves P_r^σ is an integer.

On the other hand log a_d^σ = d log2 + error. At d=1 the error has absolute value <=log(5/2). At odd d>=3, set z=2^(-(d-1)/2)<=1/2. The normalized value 1±z+z²/2 gives |error|<=-log(1-z)<=2z. Summing over all possible divisors gives |log P_r^σ−phi(r)log2|<3. Hence P_r^σ>2^phi(r)/e^3.

For r>=9 this exceeds its largest prime l: if l>=11 then phi(r)>=l−1, and the inequality holds at 11 and grows; if largest prime 7, phi>=12; if 5, phi>=8; if 3, phi>=6. For r=7 the two primitive parts are 29 and 113, both of order28. At r=1,3,5 the explicit pairs (P^+,P^-) are (5,1),(1,13),(5,41); the last 5 is imprimitive. Thus both rails have compulsory new primes for all n>=3, primitive modulo the order 4(2^n−1). This does not constrain primality of F_n directly, only the adjacent twist orders.

## The fifth-prime seam and actual torsion distinction

C_1^+=5 and C_1^-=1. Since consecutive n-1,n have gcd1, among the three odd twist parts at every Fermat rung n>=2 the only shared prime is 5: gcd(A,C_n^+)=5, gcd(A,C_n^-)=1, gcd(C_n^+,C_n^-)=1. This is exact (even across hypothetical rungs). All other odd primes are unique to the named twist. In either rail ord_l 2 is four times an odd integer, so no known or hypothetical Fermat prime other than 5 can divide these odd parts. The 5-adic depth of C_n^+ is 1+v_5(2^n−1), equal to 1 if 4 does not divide n and 2+v_5(n) otherwise. Hence divisibility by 125 starts precisely when 20 divides n, rather than at an accidental rung count.

Even the shared 5 is not a shared physical torsion line. Identify all twists over the algebraic closure with E_1. At l=5, choose i-eigenvalues ±2; X=±1 mod5. The base Frobenius 1+iX has eigenvalues -1 and 3 mod5. The quadratic twist fixes the -1 line; exactly one nonquadratic quartic twist fixes the other (3) line. These are complementary 1-dimensional CM eigenspaces. More generally different unit associates can never share a nonzero odd-order fixed point in the common identification, since their difference is a Gaussian integer of norm 2 or 4. The same numeral 5 therefore records two complementary physical registers, not two copies of one fixed point.

This links the odd-cycle Zsigmondy perspective, Gaussian twists, 3-to-5 asymmetry and the shared-prime/fixed-line distinction. It remains compatible with a sixth Fermat prime.

## Archive and replay

- [THM-5254 Zsigmondy odd-period wheels](https://github.com/eliottcassidy2000/math/commit/b5e79967755c60fcd7fdd3ed0183a6e5e475a8b8): the odd part of the multiplicative order, now a signed two-rail divisor law.
- [Fermat Hamiltonian counts, square-sum free vertices](https://github.com/eliottcassidy2000/math/commit/9269d70b5a40fec1ae7b4b6fc66ef5881e235fcb): distinguish Fermat prime itself from the new order-primes of the neighboring twist.
- [Keller fibers and elliptic torsion](https://github.com/eliottcassidy2000/math/commit/76a62a135ab8b35bf9d860c9be0e42a0a700bd37): named physical torsion fibers, here the two distinct CM eigenlines at the shared 5.
- Gauss's recent prime-specific Machin bank and the split/inert sharp budget motivate the same Gaussian split geometry, with a different observable.

Exact BigInt audit checked 4,900 signed gcd identities for r,s odd in [1,69]; first corrected rails (C^-,C^+) n=1..5: (1,5),(13,5),(113,145),(32513,33025),(2147418113,2147549185). Direct finite field point counts over 17,257,65537 independently verify all four group orders. No claims on group orders over composite F_n are made.

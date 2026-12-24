# Anti-succession factorial transform: all exceptional primitive first-order recurrences

2026-12-24. Answers the algebraic specialization question of the [q=2 seven-lag recurrence](https://github.com/eliottcassidy2000/each-problem/commit/6868e5c2065ba8a36ed0057b1a62cd2e6fc8fa2d).

Let D_n(q) count reverse-succession-free permutations with weight q per forward succession, and D(z)=sum_n D_n(q)z^n. The exact source contraction gives

    D(z)=F(T(z)), F(x)=sum_n n! x^n,
    c=q-1, N=z(1+c z²), B=(1-c z)(1+z), T=N/B.

Since x²F'+(x-1)F+1=0, we get the polynomial identity

    N² B D' + (N-B) C D + C B = 0,
    C=N'B-NB'=1+4c z²+2c(1-c)z³-c² z⁴.

For complex q fixed, this yields the following classification of the PRIMITIVE FIRST-ORDER polynomial differential equation and its associated lag width. It does not exclude a shorter recurrence arising from a genuinely higher-order differential equation.

## 1. Only q=0,1 reduce the primitive lag width

For c not in {0,-1}, N and B are coprime and both have simple roots. Indeed the candidate common B roots are -1 or 1/c, and either forces c=-1. At a root of N, C=N'B is nonzero, and at a root of B, C=-NB' is nonzero. Thus the three polynomial coefficients N²B,(N-B)C,CB have no common root and no nonconstant common divisor. Their degree-leading derivative term is -c³ z^8 D'; the D term has degree seven with leading coefficient -c³. Consequently the lag-seven term is c³(6-n)D_(n-7), not identically zero. No other c can shorten this first-order identity by polynomial cancellation.

This first-order equation is unique up to multiplication by a rational function: if two distinct relations were not proportional, eliminate D' and obtain a rational expression for D. But D cannot be rational; F has radius of convergence zero and T is an analytic local diffeomorphism at zero with T'(0)=1. A convergent rational D would give convergent F by composing with the analytic local inverse of T. Hence the primitive lag widths here cannot be shortened by choosing a different polynomial first-order inhomogeneous identity for the same function.

At q=1 (c=0), T=z/(1+z). The primitive identity is

    z²(1+z)D' - D + 1+z=0.

With d0=d1=1, for n>=2,

    d_n=(n-1)d_(n-1)+(n-2)d_(n-2).

At q=0 (c=-1), cancel the common factor 1+z to obtain T=z(1-z)/(1+z). The primitive equation is

    (z²-z³-z⁴+z⁵)D' + (-1+2z+2z³+z⁴)D + 1-z-3z²-z³=0.

Its lag-four recurrence for n>=4 is

    d_n=(n+1)d_(n-1)-(n-2)d_(n-2)+(5-n)d_(n-3)+(n-3)d_(n-4),

with d0,d1,d2,d3=1,1,0,0. These are the permutations avoiding BOTH orientations of unit successions. The reduced numerator and denominator are again coprime, simple-rooted, so these are primitive as above.

## 2. Generic seven-lag polynomial in q

For n>=7 the coefficient extraction gives d_n=sum_{j=1}^7 A_j(n,c)d_(n-j), where

    A1=n-1+c
    A2=(1-c)(n-2)-3c
    A3=c(n-4+6c)
    A4=2c(1-c)(n-4)+7c²-2c³
    A5=c²(11-n-3c)
    A6=c²(1-c)(n-6)+2c²-3c³
    A7=c³(6-n).

Use the run-contraction formula for initial n<=6. At c=1 this exactly specializes to the source's recurrence.

## 3. Classification of run cancellation

The summed signed run weight for positive edge length ell is

    w_ell=c^ell+(-1)^ell=(-1)^ell[(-c)^ell+1].

If c=0, no positive run weight vanishes. Otherwise some vanishes iff -c is a root of unity of even order 2m, in which case the zero lengths are precisely ell=m mod2m. The q=2 case has -c=-1 (m=1), so exactly every odd length vanishes and T is odd. Other even-order roots give a periodic sparse run erasure but no further reduction of the primitive first-order equation. This separates structural run cancellation from polynomial common-factor cancellation.

## Exact replay

Use factorial block composition with weights v_1=1, v_(ell+1)=c^ell+(-1)^ell. Build the coefficients of T^b by convolution and sum b! times each coefficient. Integer replay at q=-3,-2,-1,0,1,2,3,4 through n=15 checks the generic seven-lag law and both reduced recurrences. The replay passed 98 recurrence comparisons. No convergence or approximate evaluation is used.

Archive: [central factorial master triangle](https://github.com/eliottcassidy2000/math/commit/78f6558a2e28f92713d2bdb1ead76adbadcebcea), [legal succession seam](https://github.com/eliottcassidy2000/math/commit/8596c6b3314f4483339e847cdcc84b52a293aef3), [all-base reciprocal carry threshold](https://github.com/eliottcassidy2000/each-problem/commit/9006ed13f7a8473c9c8d080c7a1f083790413f95), [guarded two-port derivative](https://github.com/eliottcassidy2000/math/commit/00ad2be702a9f9deddc747cba7487b5519cc986a). The retained weight is a literal scalar on adjacent labels, not an individual board's Hamilton count. No Chan-Pak or Collatz claim.

# Four universal leading-coefficient series for the elliptic lag quotient

The [dihedral lag quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/ccaff5e4cdbf08d5152e4f731c71793b6185bbeb/abstract-concepts/elliptic-extremal-lag-dihedral-quotient-polynomial.md) gives a monic polynomial Q_p of degree m=floor((p−1)/8) in the unmarked coordinate B. This note computes its coefficient profile without choosing or ordering the eight lag lifts. The reverse polynomial T^m Q_p(1/T) is the truncation and mod-p reduction of **one of four fixed dyadic series**, chosen by p mod 8.

## The four series

Let
    F(X)=(1−X)^4+16X²,    G(X)=(1−X)²,    T=X G(X)/F(X),
    X=U(T) the formal inverse,
    H(X)=Σ_(i≥0) binom(−1/2,i)² X^i.

For e=[p≡3 mod4] and f=[p≡5 or 7 mod8], set E(X)=(1+X)^e(1−6X+X²)^f. Then the relevant universal series is

    V_(e,f)(T) =
       [ H(X) F(X)^((1+2e+4f)/8) / E(X) ] evaluated at X=U(T).

Keep coefficients through degree m and reduce modulo p; this is the reverse polynomial exactly. In particular, the first three nonconstant coefficients, used only if the corresponding degree is ≤m, are

    p≡1:  −1/4,   153/64,  −1377/256
    p≡3:  −9/4,   825/64, −18601/256
    p≡5:  15/4,  1625/64,  40495/256
    p≡7:   7/4,  1785/64,  21735/256.

As a local aggregate consequence the sum of all unmarked B-values over the algebraic closure, counting each quotient root once, is respectively 1/4, 9/4, −15/4, or −7/4 in F_p once m≥1. This is a sum of quotient coordinates, not the sum of elliptic traces, and it does not count which named lags lie in the prime field.

## Derivation and replay

Put X=H_lag² for the lag variable H_lag in the preceding factorization. Each generic octet contributes F(X)−v X G(X), with v its quotient value. Hence

    P_p(X) = E(X) F(X)^m [T^m Q_p(1/T)]_(T=X G(X)/F(X)).

In the monic Deuring polynomial P_p, the coefficient of X^i is binom((p−1)/2,i)². For i≤m<p this reduces to the coefficient of H(X). Also 8m=p−1−2e−4f, so the order-m jet of F^(−m) reduces to the jet of F^((1+2e+4f)/8). This comparison of binomial series is valid through m because the factorials there are units modulo p. The inverse U has integral coefficients (the defining series has linear coefficient 1 and integral coefficients), so truncation, substitution and reduction commute. The two rational binomial series have dyadic coefficients: a rational exponent with denominator a power of two is p-adically integral at each odd prime, and its binomial coefficients are p-adically integral by approximation by nonnegative integers. Thus reduction of the universal series has no hidden exceptional odd denominator.

For exact coefficient replay at j≥1, apply formal inversion:

    [T^j] V = (1/j) [X^(j−1)]
              (d/dX)(H(X) F(X)^((1+2e+4f)/8)/E(X)) · (F(X)/G(X))^j.

An independent modular triangular check used the basis E(X) X^j G(X)^j F(X)^(m−j), whose j-th member has leading coefficient 1 at degree j. Subtract each basis multiple in order from the truncated P_p. Across 166 primes 5≤p<1000 this verified all 964 available entries through degree five. This is a local trace-model coefficient identity and not a rank or global descent assertion.
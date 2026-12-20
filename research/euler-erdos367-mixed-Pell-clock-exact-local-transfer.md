# Exact odd–even coprimality for the two Pell residual clocks

The [balanced cubic construction](https://github.com/eliottcassidy2000/math/blob/9765052430bfac23dbdb5261ebc3cb3f587b4d6b/research/shannon-erdos367-balanced-dyadic-odd-full-residual-log-three-quarters.md) uses X_s=(a^s+a^(-s))/2 and the odd clock L_m=a^(-(m−1)/2)(a^m−1)/(a−1), where a=2+sqrt(3) and m is positive odd. The old supports separate for **every** positive even s and odd m, not just the dyadic family. And the odd clock has the matching exact intersection law:

    gcd(X_s,L_m)=1,       gcd(L_m,L_n)=L_gcd(m,n)   (m,n positive odd).

Here all the displayed integers are odd and prime to three. At an odd prime q different from three, work in the quadratic algebra: a−1 has norm −2 and is a unit, so divisibility of L_m by q^k is equivalent to a^m=1 modulo q^k. Bézout gives the gcd identity prime power by prime power. Meanwhile X_s=0 modulo q implies a^(2s)=−1, incompatible with a having odd order. The [even-clock gcd rule](https://github.com/eliottcassidy2000/math/blob/b2ed5b1f9b27c18fc89620c21393bf7011a16d4a/research/euler-erdos367-pell-promotion-clock-compatibility.md) handles overlaps within the other bank.

For a sharper CRT description, let R be a product of the missing prime-power depths of X_s, and T the analogous product for L_m. Exact valuation transfer characterizes the marked indices as

    t = 1+sR mod 2sR,       2t+1 = 0 mod mT.

The first congruence fixes the odd multiplier and its valuation divisibility, and the second prices all odd-clock lifts by the same unramified LTE. Let D=gcd(2sR,mT), necessarily odd. These two requirements are compatible exactly when

    D divides 3.

Indeed reducing the first congruence modulo D gives t=1, and the second gives 2t+1=0. Conversely this condition is exactly the generalized CRT condition. When compatible, the full feasible ladder has step lcm(2sR,mT), with smallest positive index found in one such period. Thus coprimality of the prime supports alone is not sufficient: the *seed lengths* can still conflict. The exceptional common factor three is allowed precisely because the two clocks test t−1 and 2t+1. This supplies exact routing for joint promotions, not a new #367 exponent.

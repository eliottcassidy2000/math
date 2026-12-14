# Sharp quintic cutoff for nonshortcut Type II residue collisions

Fix m≥4 and Y≥1, D=mY−1. Following the [two-half divisor representation](https://github.com/eliottcassidy2000/math/blob/c9c8327df8b1542a99493fe5bc7ccd95e2b54574/research/erdos_straus_terminal_residue_width_divisor_involution_and_pell_collisions.md), witness addresses are divisors of Y² modulo D. A **shortcut** collision has addresses d and mYd. The least Y for *any* nonshortcut collision among the divisors is exactly

    Y0 = m(m²+1)(m²+2).

At this row the unique nonshortcut collision has smaller address (m²+1)² and larger address m²(m²+2)². This is an algebraic cutoff, hence a necessary cutoff also for fixed-prefix hits; the equality row is never attainable in the fixed +1 prefix. No primality assumption is used.

## Normalize the collision twice

A collision is between a small address d<Y and a large address Y²/e with e<Y (the midpoint cannot collide). Thus de≡Y² mod D. Write de/Y²=A/B in lowest terms. Both A and B are positive, A<B, B−A=kD for an integer k≥1. Since d,e|Y², both exponents of de relative to Y² have absolute value bounded by the corresponding exponents of Y²; hence AB|Y². Put b=Y²/B, so A|b. The collision equation becomes

    Y²=b k m Y + b(A−k).

First b≤Y/m, from B≥D+1. If A<k, then 0<b(k−A)<bk≤Y²/D<Y, impossible since that difference is divisible by Y. Here bk≤Y²/D follows from kD<B and bB=Y². If A=k, then B=k(D+1) and coprimality gives A=k=1. Then de=b=Y/m and Y²/e=mYd: exactly the shortcut.

Otherwise let j=Y−bkm≥1. Then b(A−k)=jY. Using Y≡j mod b gives b|j². Write ℓ=j²/b≥1 and t=b/A≥1. These marks obey

    A=k+jkm+ℓ,
    j²=ℓ t(k+jkm+ℓ).

Reduce the second relation modulo j and put u=ℓ t(k+ℓ)/j, a positive integer. Then

    j=ℓ t k m+u,
    u²=ℓ t(k+ℓ−ukm).

The second factor in parentheses is a positive integer. Hence ℓ≥ukm−k+1≥um and u²≥ℓ≥um, so u≥m and ℓ≥m². Now j≥m³+m and

    b=j²/ℓ = ℓ t² k² m² + 2 t k m u + u²/ℓ > m⁴+2m².

Since b is integral, b≥(m²+1)². Applying Y=bkm+j proves Y≥Y0.

Equality forces k=t=1, u=m, ℓ=m². It gives b=A=(m²+1)² and B=m²(m²+2)², which are coprime. Direct calculation gives Y0²=bB and B−b=mY0−1. Moreover de=bA=b², with both d and e divisors of Y0². At primes dividing b, their exponents must each reach the full exponent of b in Y0², since gcd(b,B)=1. Thus d=e=b. Conversely this gives the displayed pair and proves sharpness before imposing prefix eligibility. The obstruction is a second integrality condition: the first normalization alone only sees b|j²; the second forces u²≥um.

## Scope and relation to the earlier cube cutoff

The [cubic cutoff](https://github.com/eliottcassidy2000/math/blob/b2555d777f3429b445c774b3619e1b68ddc68f78/research/erdos_straus_fresh_power_cubic_cutoff_and_small_base_cubes_20261214.md) concerns moduli with a fresh exponent at least three. Here Y, not D, is the cutoff, and the phenomenon is two divisor witnesses collapsing to one residue even before imposing primality. The two results concern different marked operations. At m=4 the first algebraic nonshortcut collision is 289 and 5184 at Y=1224, D=4895, a nonattainable prefix row; the first nonshortcut prime example in the peer's replay occurs at Y=132840. The equality family has D=(m²+1)³−(m²+1)−1 and is related to the cubic-shift algebra in the earlier Type II Pell lane, but no conclusion about prime values of that polynomial is required.

Below Y0 the exact number of distinct eligible classes is the number of eligible divisors of Y² minus the number of divisors d|Y/m passing d≡−Y mod gcd(D,L). Interpret the subtraction as zero when m∤Y. This follows from the multiplicity-two theorem and the complete shortcut classification below the wall.

## The equality is never a fixed-prefix hit

At Y0 the terminal modulus factors as

    D=(m³+m²+2m+1)(m³−m²+2m−1).

The factors are odd and relatively prime: any common odd prime would divide both m(m²+2) and m²+1, which are coprime. Each factor is below Y0 for m≥4. Every prime power dividing D therefore lies below Y0. For any such power h, the earlier row v=Y0−h satisfies h|mv−1. Thus gcd(D,L)=D, so the equality row is never attainable in the fixed prefix.

There is also a gap after algebraic equality. If u<2m, then u²/ℓ≤u/m<2 forces t=1 and v=k+ℓ−ukm=1. The equation becomes u(km−u)=k−1. For k≥2, a positive integer gap km−u would give u≤k−1, whereas ℓ≥ukm−k+1 and u²≥ℓ would imply u(km−u)≤k−1 with km−u>km−k≥k, a contradiction. Equivalently the polynomial u²−kmu+k−1 is negative throughout 1≤u≤km−1 and positive for u≥km when k≥2. Hence k=1, u=m, exactly the equality case. Every other collision has u≥2m and ℓ≥2m². The same estimates give j≥2m³+2m and b≥2m⁴+4m²+1, so any nonshortcut collision on an attainable row requires Y≥2m⁵+6m³+3m. This stronger bound is not claimed sharp.

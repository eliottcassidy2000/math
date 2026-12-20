# Balanced cubic log^(3/4) gains by a dyadic seed and an odd seed

This strengthens [the full-residual iterated gain](https://github.com/eliottcassidy2000/math/blob/a057170cb03f88f9c6cbcae6e298490dfb5a3ec4/research/shannon-erdos367-cubic-full-residual-iterated-log-three-halves.md) and the [fixed-clock balanced log gain](https://github.com/eliottcassidy2000/math/blob/71f287849a68dc685c37cc4352ef3ceba74e1867/research/heraclitus-erdos367-balanced-cubic-log-gain-two-residual-clocks.md). Infinitely often actual consecutive pairs obey the simultaneous bounds
```
B_3(N), B_3(N+1) >> N^(3/4) (log N)^(3/4)/(log log N)^(3/2).
```
Hence in particular for any fixed ε>0 each is >>_ε N^(3/4)(log N)^(3/4−ε). The product loses a log-log factor relative to the one-site-concentrated sharp log^(3/2) gain. This is a lower bound, not a proof of Erdős #367.

Write a=2+√3, use the same two Pell residual sequences with N_t=4Y_t³X_(t−1), N_t+1=V_t³W_(t+1). Select s=2^j (j≥2), m=2s+1, P=X_s and S=W_((m+1)/2). Then
```
P=(a^s+a^(-s))/2,
S=a^(-s)(a^m−1)/(a−1).
```
Both are positive odd integers prime to 3, and P,S are comparable to a^s with absolute constants. The second parity statement follows also from S=sum_(h=−s)^s a^h=1+2 sum_(h=1)^s X_h; mod 3 use a≡−1.

## Disjoint clock supports without prime-factorization assumptions

Any q|P is odd, ≠3. In the unramified quadratic algebra mod q, a^(2s)=−1, so its order is exactly 4s (s a power of two). Because conjugation inverts a, that order divides q−1 or q+1, forcing q≥4s−1>m. In particular gcd(P,m)=1. Any q|S instead gives a^m=1, odd order, because a−1 has norm −2 and is invertible mod q. Hence gcd(P,S)=1. The dyadic s is coprime to mS². Consequently 2sP² and mS² are coprime.

Prescribe simultaneously
```
t ≡ 1+sP² mod 2sP²,
2t+1 ≡ 0 mod mS².
```
The Chinese remainder theorem gives a positive t≤2smP²S². The first multiplier (t−1)/s is an odd multiple of P². The second multiplier (2t+1)/m is a positive integer multiple of S². For all q|P or q|S, the odd-prime LTE calculations of the previous note therefore raise each old valuation e to at least 3e. The first residual contains P³ and the second contains S³.

These promoted residuals multiply independent of their marked cubes. A q|P cannot divide Y_t, as a^(2t)=1 together with a^(2s) raised to the odd multiplier gives a²=−1, impossible mod q since a+a^(-1)=4. A q|S cannot divide V_t, because that would require a^(2t−1)=−1 although a has odd order. Thus
```
B_3(N_t) ≥ Y_t³ P³,    B_3(N_t+1) ≥ V_t³ S³.
```

## Size comparison

Put P≈S≈M≈a^s. Then t≤C s² M⁴, so each of P³,S³ is >> t^(3/4)/s^(3/2). Conversely t−1 is a positive multiple of sP², hence log t≫s. Since N_t is comparable to a^(4t) and the two cube bases are comparable to N_t^(1/4), each extra factor is
```
>> t^(3/4)/(log t)^(3/2)
>> (log N_t)^(3/4)/(log log N_t)^(3/2).
```
As s ranges through powers of two, t is unbounded. This proves the balanced bounds. Unlike a fixed-list clock argument the number and values of prime factors can vary freely. The use of a dyadic order and odd order is what allows every factor to be promoted jointly, with no hypothesis on which primes divide the seeds.

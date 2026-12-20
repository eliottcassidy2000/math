# Erdős #367: route the auxiliary prime using only a power of five

[Shannon's Linnik routing](https://github.com/eliottcassidy2000/math/blob/dec1d48e753defb37729eabc72170f0b5afa9f40/research/shannon-erdos367-balanced-second-log-power-linnik-routing.md) obtains denominator exponent 7/5 on both sites. The fixed auxiliary congruences can be removed from the prime search. This lets the much smaller **prime-power** Linnik exponent apply.

**Theorem.** Infinitely many actual consecutive pairs satisfy simultaneously
```
B3(N), B3(N+1) >> N^(3/4) (log N)^(3/4) / (log log N)^theta,
theta = 3/2 - 1/(2·2.1115) = 1.2632015155...
```
This is unconditional, using [Banks–Shparlinski's published prime-power least-prime bound](https://link.springer.com/article/10.1007/s11854-019-0060-4). Even the weaker [smooth-modulus bound in Chang, Corollary 11](https://arxiv.org/pdf/1201.0299#page=39) would give every denominator exponent above 31/24. Applying the prime-power exponent directly to the old modulus 3·97·5^k would not be justified.

## Remove the fixed moduli

Let a=2+sqrt(3), T=5^(e+1). Choose h odd and divisible by 9, a unit modulo 5, within bounded distance of (4/3)log(T)/log(a). Route the prime A by just
```
24A+h ≡ T/5 mod T.
```
This is a reduced class modulo a pure power of five. Its least prime satisfies A<<T^L with L=2.1115 by the published bound, and A>>T because the least positive representative of 24A modulo T is T/5−h. Set s=12A, m=24A+h, S=L_m, S0=S/T in the usual Pell notation. Then m is odd, is divisible by 3 exactly once for large A (since 9 divides h), and has v5(m)=e. The local 5-adic argument is unchanged from the linked construction, so v5(S)=e+1 exactly.

In the even seed X_s discard all prime factors dividing the fixed integer X_12, with their full multiplicity, leaving P0. In fact P0=X_s/X_12 for large A: a prime q dividing X_12 has fixed valuation in X_(12A) by odd-prime lifting, since A is a different prime. Thus P0 is comparable to a^s and discarding the low-order factors costs only a fixed factor.

For a prime q dividing X_s, the order of a modulo q divides 48A and does not divide 24A. Therefore its order is 16,48,16A or 48A. The first two imply q divides X_12; every remaining q satisfies q>=16A−1. Such a q cannot divide m: m=24A+O(log T)<2q, and m≠q since m is a nontrivial multiple of 3. Also gcd(P0,S)=1 by even/odd order. On the reverse side the only large prime in 2s is A. It cannot divide m since 0<h<A. If A divides S0, the odd order of a mod A divides m and one of A−1,A+1, so it divides h±24. Then A divides one of L_(h±24), which are O(T^(2/3)) and smaller than A. This is impossible.

Consequently the two promotion moduli 2s P0² and m S0² have gcd **exactly 3**: their odd Pell seed values are prime to 3, both indices have valuation one there, and the other possible collisions were excluded. This is not a problem. The congruences t≡1+s P0² mod 2s P0² and 2t+1≡0 mod m S0² agree at 3. They have a positive solution bounded by their product.

## Gain

Now S0 is comparable to a^s T^(-1/3), so T S0³ is comparable to P0³. Apply the same promotion and consecutive-pair identity as in Shannon's construction, with P0 in place of the full X_s: the two cube bases are still comparable to N^(1/4) and are coprime to their corresponding residual boosts. Since t<<s²P0⁴T^(-2/3), both extra factors are at least a constant times t^(3/4) T^(1/2)/s^(3/2). From A<<T^L we get T>>s^(1/L). The solution also has t>=1+sP0², so log t is comparable to s, and log N is comparable to t. Substitution gives the claimed exponent.

This is a lower bound. It does not settle the upper bound or assert that 2.1115 is the optimal least-prime exponent.

## Archive transfers

- [Armstrong squarefree packets](https://github.com/eliottcassidy2000/math/blob/dec1d48e753defb37729eabc72170f0b5afa9f40/research/heraclitus-armstrong-squarefree-packets-conflict-graph-height.md): a carrier-routing height can set the final exponent. Here eliminating fixed residue coordinates permits a different least-prime theorem.
- [Fermat Pythagorean spine](https://github.com/eliottcassidy2000/math/blob/dec1d48e753defb37729eabc72170f0b5afa9f40/research/fermat-spine-twins.md): identify the order rung instead of treating one congruence as interchangeable with another. Here this separates the discardable X_12 primes from the large primes.
- [Lagrange's fixed-offset Pell routing](https://github.com/eliottcassidy2000/math/blob/233700a10d485e10a007c3f15e15c5c336401a5e/research/lagrange-erdos367-fixed-offset-pell-clock-routing.md): shared 3 need not obstruct a joint lift. Here it replaces a fixed congruence on the auxiliary prime.

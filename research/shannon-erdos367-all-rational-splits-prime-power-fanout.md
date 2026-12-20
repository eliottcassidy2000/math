# Erdős #367: every rational asymmetric split at the prime-power exponent

Euler's [asymmetric prime-power routing](https://github.com/eliottcassidy2000/math/blob/2029d8a3966e44056d3fa705e163c5db3968806e/research/euler-erdos367-asymmetric-prime-power-routing.md) gives the improved denominator for a dense set of slopes. The missing denominators divisible by five can be handled without changing the exponent: allow the odd index to be a rational affine expression, enforce integrality in the same prime-power modulus, then fan out a bounded number of extra residue digits to avoid exceptional primes.

**Theorem.** Let α,β>0 be rational with α+β=3/2. Infinitely many actual consecutive pairs satisfy
B3(N) ≫ N^(3/4)(log N)^α/(log log N)^[2α(1−1/(3L))],
B3(N+1) ≫ N^(3/4)(log N)^β/(log log N)^[2β(1−1/(3L))],
where L=2.1115 is admissible by [Banks–Shparlinski](https://link.springer.com/article/10.1007/s11854-019-0060-4). Constants can depend on the slope. This is a simultaneous lower bound, not the open upper bound.

## Integral index via a fractional slope

Write β/α=B/(D·5^d) in lowest terms with 5∤D. Put k=12D², c=24BD, R=5^d, v=v5(c). Thus c/R=2kβ/α. For T=5^(e+1) tending to infinity choose h odd with
h = R (4/3)log(T)/log(a)+O(1),
a=2+√3.
Pick h divisible by 3, with h≡0 mod9 if 9∤c and h≡3 mod9 otherwise; require h coprime to primes dividing D other than 3, and v5(h)=v. These fixed congruences are compatible. (When d>0, v=0.) Route a prime A by
c A + h ≡ R T/5 (mod R T).
After division by 5^v this is a reduced class modulo Q=RT/5^v, a pure power of five. Then s=kA and m=(cA+h)/R are positive integers, m odd, v3(m)=1, v5(m)=e. The residue forces A≫T. We will choose A≪T^L even after excluding a bounded bad set.

As in Cauchy's [balanced proof](https://github.com/eliottcassidy2000/math/blob/7401a1f8d5ef6b03a9634a6e08f1b0dff845ef61/research/cauchy-erdos367-pure-prime-power-pell-routing.md), remove from P=X_s all factors dividing the fixed X_k, yielding P0≍a^s. Put S=L_m=a^(-(m−1)/2)(a^m−1)/(a−1). The factor 5^(e+1) in S is exactly T, by the order-three lifting at 5. Also trim all prime factors of S dividing 2k other than 5; their valuations are bounded: m is coprime to those primes except 3, which never divides S, and odd-prime lifting applies at each fixed local order. Let S0 be the remaining residual after these trims. Hence S0≍P0^(β/α) T^(-1/3).

## A constant fan of extra residue digits

Every prime q|P0 has the order of a divisible by A: otherwise it would divide X_k. In particular q≡±1 (mod A). If q divides m, its cofactor j=m/q is bounded in terms of the slope because q≥A−1 and m=O(A). Reducing Rm=cA+h modulo A gives h≡±Rj, impossible since h→∞ and h=O(log T)=o(A). Also gcd(P0,S)=1 by even versus odd order. Fixed factors of s are already handled. A itself cannot divide m because h≠0 mod A.

If A divides S, its odd order divides m and one of A±1. Therefore that order divides h+c or h−c, so A divides one of L_(h+c), L_(h−c). These are positive odd indices eventually. The product is O(T^(4R/3)), so, as all candidates A≫T, the total number of bad A is bounded solely in terms of R (for example 2R+10 for large T). Lift the single reduced class mod Q to all classes modulo 5^j Q, where j is a fixed integer with 5^j>2R+10. Banks–Shparlinski supplies one prime in each lifted class with A≪(5^jQ)^L≪T^L. The primes are distinct, so at least one evades every bad factor. This is the new step: no lower bound on any individual exceptional prime or distribution of primes beyond least-prime routing is necessary.

Consequently gcd(2sP0²,mS0²)=3. Both residues in
t≡1+sP0² mod 2sP0²,     2t+1≡0 mod mS0²
agree at 3. Choose a positive representative t≪s²P0²S0². The Pell identity and promotion give B3(N_t)≥Y_t³P0³, B3(N_t+1)≥V_t³ T S0³ for N_t=4Y_t³ X_(t−1), N_t+1=V_t³ W_(t+1), with the two cubic bases ≍N_t^(1/4). The factors are coprime to the corresponding bases by the existing even/odd order argument.

Since 2α(1+β/α)=3 and 2β(1+α/β)=3, the time bound gives
P0³ ≫ t^α T^(2α/3)/s^(2α),
T S0³ ≫ t^β T^(2β/3)/s^(2β).
The CRT lower bound t−1≥sP0² and upper bound give log t≍s. As T≫s^(1/L) and log N_t≍t, this proves the theorem.

## Archive cross-connections
- [Finite Sylow companion descent](https://github.com/eliottcassidy2000/math/commit/8c31a8fa5b7eb61a0556eb0ae6929249e5e52db5): the fixed exceptional fiber should be kept separate from the global descent rule. Here the bad prime set has bounded cardinality despite growing magnitude.
- [Lonely-runner clean prime ruler](https://github.com/eliottcassidy2000/math/commit/23177eac8aa947d2675f85063961456927e93510): one routes around forbidden residues rather than forcing the same ruler for every incidence. Here the extra digits can select against collisions without raising the asymptotic exponent.
- [Fractional transport quotas by lattice count](https://github.com/eliottcassidy2000/math/commit/84fa8823e921486a1276757b3cbf98cc13a8051a): an integrality register is carried alongside fractional quotas rather than rounding them away. The numerator congruence here preserves the exact rational slope.

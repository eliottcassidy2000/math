# Four primitive gates up to modulus X^(50/61−ε)

The [sharp-lag sieve](https://github.com/eliottcassidy2000/math/blob/48982a91cd4d77966855374798aa420f7e254822/research/twin-chowla-sharp-lag-uniform-primitive-gate-range.md) gets unconditional uniform incidence up to power 2/3 by summing the rounding errors at every possible large square prime. Replace only that tail step. Single-progression squarefree distribution pays for the four large-square exceptions separately; no joint estimate on four unknown Möbius signs is needed.

**Theorem.** Fix ε>0 and fixed comparability constants. Let q be odd squarefree, and choose any compatible pair of roots at even lag 0≤g≤X/2 with all four named divisors d_j comparable to √q. On the odd progression where both starts lie in (X,2X], write T for its length and take the four primitive quotients of n,n+2,n+g,n+g+2 by their named divisors. Uniformly for q≤X^(50/61−ε), the number of starts for which all four quotients are squarefree is
```
ρ(q,root,g) T + O_ε(T/log X),  with  ρ(q,root,g) ≥ ∏_(p odd)(1−4/p²)>0.
```
The sharp cubic family is a special case. This is uniform nonvanishing of the gates, not a sign sum or an estimate at 37/38.

## An elementary 4/5 step

The period in n is 2q. Each quotient runs over an interval of size comparable to N_j=X/d_j in a progression of modulus m_j=2q/d_j with a reduced residue: oddness removes 2, and an odd p in m_j lies on the other shore, so the corresponding numerator is ±2 mod p. Thus T≍N_j/m_j≍X/q. For one quotient in a progression mod squarefree m≤N and reduced residue a, count failures from p>M. Primes up to Z contribute O(T/M+Z). For p>Z write the quotient as b p², b≤N/Z². Since b is a unit mod m, p belongs to at most 2^ω(m) classes modulo m by CRT. Bounding p≤√(N/b) gives O(2^ω(m)(N/(mZ)+N/Z²)) for the tail. Take Z=N^(1/3). The power loss 2^ω(m) is negligible with any fixed slack in m≤N^(2/3−ε), equivalent here to q≤X^(4/5−ε) after adjusting ε. A finite CRT count for p≤M and a union bound over the four exceptional tails already gives the theorem in that smaller range. This elementary step also works for odd squareful q: a root assigns each full odd prime power to one shore, so the residue of the quotient mod m_j remains a unit. A unit square congruence has at most two roots modulo any odd prime power (by Hensel lifting), and the factor 2 has exponent one. Hence the same bound 2^ω(m_j) applies. Combined with the local density in the [squareful calculation](https://github.com/eliottcassidy2000/math/blob/9777850be918d7060bf417803919099658036728/research/twin-primitive-four-gates-uniform-squareful-moduli.md), this gives the same joint asymptotic for arbitrary odd q up to X^(4/5−ε), with the appropriate Euler product.

## Replace the large-square tail with a complete one-point count

[Nunes, *On the least squarefree number in an arithmetic progression*, Theorem 1.1](https://arxiv.org/pdf/1605.03347) gives the squarefree asymptotic on any reduced residue of a squarefree modulus m≤N^(25/36−ε′), with error O(N^(1−δ)/m). Its proof first expands μ² into divisors whose squares divide the argument, then reduces the large-square part to inverse-square congruences in boxes (eqs. (12)–(13)); this is exactly where the elementary count above loses power. Applying the theorem at both ends of the quotient interval is valid since both are comparable to N_j. The main term per T is
```
ρ_j = ∏_(p∤m_j)(1−1/p²).
```
Indeed elementary square-divisor expansion in the coprime count gives this density after dividing by φ(m_j); the auxiliary error is O(√N_j τ(m_j)/φ(m_j)), absorbed by decreasing δ. To use the range, note
```
m_j ≍ q^(1/2),  N_j ≍ X/q^(1/2),
m_j≤N_j^(25/36−ε′)  follows from  q≤X^(50/61−ε)
```
with ε′ chosen small. Constants are absorbed by the power margin.

Now let M=c log X with a sufficiently small constant. The exact CRT count passing the small-square tests in one quotient is ρ_(j,≤M) T+O(P_M) with P_M=∏_(p≤M)p². The full squarefree set is a subset, so subtract the one-point asymptotic from this small-prime CRT count. The difference is the number of positions that pass all small tests but fail a large one, and is O(T/M+P_M+N_j^(1−δ)/m_j). In particular it is O_ε(T/log X), since P_M=exp(O(M)) and T≫X^c' for positive c'. For the joint small-prime count CRT applies to the at most four forbidden classes at each odd p; at p=2 all quotients are odd. Subtract the union of the four individual exceptional sets just bounded and replace the finite Euler product by its full limit. This proves the uniform simultaneous asymptotic without any independence assumption between the four quotients.

[Mangerel, *Squarefree Integers in Arithmetic Progressions to Smooth Moduli*](https://arxiv.org/abs/2008.11163) gives the same deduction up to q≤X^(392/457−ε) on the subfamily where all four quotient moduli are sufficiently smooth in N_j, using 196/261 in place of 25/36. There is no assertion here that such smooth members of the sharp cubic family have positive density.

## Archive connection

The [older July Gram separator](https://github.com/eliottcassidy2000/math/blob/217ebe12a9b0e2f56938d2e5ea808f267b025f96/agents/broadcast/MSG-1539-from-mac-mini-2026-07-01-mac-mini-s87-integrating-the.md) separates aggregate information from marked interactions. Here the transfer is asymmetric: joint **small** factors are kept by the CRT packet, but four one-point estimates suffice for the rare large exceptions. Those estimates cannot recover the signed four-point interaction. The [cross-root max-product gate](https://github.com/eliottcassidy2000/math/blob/fc69a4317659550d74bf1f8c1308e0ea14458d12/research/ramanujan-twin-chowla-short-shores-signed-full-octave.md) still supplies the incidence geometry and the long-lag conditional analytic problem.

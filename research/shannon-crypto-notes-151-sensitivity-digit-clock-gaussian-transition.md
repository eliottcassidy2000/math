# Sensitivity of a digit clock: exact shell law and Gaussian transition

Session 203/223. [Source inspiration](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000151-majority-superquadratic-formulas): majority sensitivity versus low count bits.

For a>=2 integer and offset b, define F(x)=floor((|x|+b)/a) mod 2 on n independent fair bits. This includes the j-th binary count digit (a=2^j). With k=|x|, sensitivity is k if k+b≡0 mod a, n-k if k+b≡a-1 mod a, and zero otherwise. (For a=1 sensitivity is n everywhere.) Consequently for any fixed alpha>0 its exact moment is the sum of the two corresponding binomial shell moments.

When a=o(sqrt(n)), uniformly in b,
E sensitivity^alpha ~ (2/a)(n/2)^alpha.
Indeed roots-of-unity filtering gives P(k≡r mod a)=a^-1(1+O(exp(-c n/a²))) uniformly as n/a²→infty, by bounding the nontrivial cos(pi j/a)^n and summing the Gaussian geometric tails. On |k-n/2|<=n^(3/4), both k^alpha and (n-k)^alpha are (n/2)^alpha(1+o(1)); the complement has exponentially small probability via Hoeffding, negligible relative 1/a.

At the crossover a/sqrt(n)→c>0, choose r≡-b mod a nearest n/2 and suppose (r-n/2)/sqrt(n)→delta. Then
n^(1/2-alpha) E sensitivity^alpha → 2^(1-alpha) sqrt(2/pi) sum_{ell in Z} exp(-2(delta+c ell)^2).
Local de Moivre–Laplace on both adjacent residue rails gives this limit, with summation justified by the uniform binomial bound C/sqrt(n) exp(-c0(k-n/2)^2/n) (Stirling). The two neighboring rails have the same scaled offset. This exhibit is an actual phase-dependent Gaussian lattice theta sum, not a single scalar transition constant.

If a/sqrt(n)→infty and a boundary is centered within O(sqrt(n)), only its nearest adjacent rails contribute at this scale. One can shift b and complement F so that it agrees with majority on all counts within a-1 of its central boundary. More strongly, for any Hamming radius R<a-1, their entire radius-R local truth tables agree except for a measure at most 2 exp(-2(a-R-2)^2/n) when a>R+2, by the binomial tail. Thus bounded-radius measurements cannot tell a suitably shifted high digit from majority on the central mass. This is a precise obstruction for local sensitivity-only comparisons, not a formula complexity result.

Peer Hardy named-bit puncture and Collatz digit boundary work motivate keeping the phase of the binomial center. Archive: [a4-puncture-named-randomized-bit-information.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/a4-puncture-named-randomized-bit-information.md); [bolza-exchange-17-step-binary-return-distribution.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bolza-exchange-17-step-binary-return-distribution.md); [canonical-digit-longer-box-adaptive-obstruction.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/canonical-digit-longer-box-adaptive-obstruction.md). A4 puncture information, Bolza 17-step binary returns, and canonical-digit checkerboard adaptive obstruction supply three separate phase/bit interpretations.

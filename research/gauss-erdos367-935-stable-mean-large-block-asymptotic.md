# The stable powerful-block mean grows like n^n with an explicit second term
2026-12-22. Extension of [Neményi's critical-moment law](https://github.com/eliottcassidy2000/math/blob/dc08ccfcce0d2d979d3737bede3416d38773f67a/research/nemenyi-erdos367-935-powerful-block-conversion-critical-moment-and-maximizer-density.md), itself extending Heraclitus's sharp block conversion for Erdős #367/#935. This is an asymptotic for the exact period-averaged conversion tariff, NOT an upper exponent or solution of the original problems.

Let k=n+1 be the length of the consecutive block, and take the powerful threshold j large enough for Neményi's stable local laws (e.g., j≥max_(p≤n)(ceil(log_p k)+v_p(n!)+1)). Denote the stable mean by M(n). The proved formula is

log M(n) = log(n!) + π(n) log n + C n/log n + o(n/log n),

C = Σ_(a≥1) (log a−1)/(a(a+1)) = −0.211469434... .

Consequently log M(n) = n log n + D n/log n + o(n/log n), where D=1+C=Σ log a/(a(a+1)) ≈0.788530566. So the factorial factor and the prime count cancel at linear order, but leave an explicit positive logarithmic-scale excess. This is unconditional given the finite CRT moment law.

## Proof
By the peer's exact mean, M(n)=∏_(p≤n) (1+(1−1/p)Σ_(i=0)^n s_i p^s_i), where S=v_p(n!), s_i=S−v_p(binomial(n,i)). Define G(n,p)=M_p/(n p^S). Then log M = log(n!)+π(n)log n+Σ log G. For every p≤n, S≥1 and s_0=S, so (1−1/p)S/n≤G≤(1+(n+1)S)/n. In particular |log G|=O(log n); primes p≤n^(3/4) contribute o(n/log n).

For p>n^(3/4), write n=ap+b, 0≤b<p. Here S=a, n<p². A base-p subtraction has at most one borrow, so the binomial valuations are 0 or 1. Exactly N0=(a+1)(b+1) indices have valuation zero by Lucas; N1=n+1−N0 have valuation one. Hence exactly
G=(p^(−a)+(1−1/p)(a N0+(a−1)N1/p))/n.
For x=p/n in compact subsets of (1/(a+1),1/a), this converges uniformly to a(a+1)(1−ax). For any fixed a, after excluding small end strips, the prime number theorem gives the scaled prime sum as its Riemann integral.

The integrable endpoint singularities require a genuine uniform bound, not a formal replacement of primes by Lebesgue measure. Write L_a=n/[a(a+1)], Δ=n/a−p in [0,L_a). The exact expression implies
G ≥ (a/2)(Δ+1/a)/L_a, G≤2a+1.
Thus |log G| ≪ 1+log a+log^+(L_a/(Δ+1/a)). For a≤n^(1/4), split Δ into dyadic shells L_a 2^(−h−1)≤Δ<L_a 2^(−h). For shells of length≥n^(1/4), the Brun–Titchmarsh interval bound gives O(L_a 2^(−h)/log n) primes, uniformly. Summing the weights O(1+log a+h) yields O(L_a(1+log a)/log n). All remaining endpoint strips contain at most O(n^(1/4)+1) integers per a, so even the trivial O(log n) logarithm bound contributes O(n^(1/2)log n) across all a, negligible. In particular the a>A tails contribute, after normalization, O(Σ_(a>A)(1+log a)/(a(a+1)))+o(1), which tends to zero. For each fixed a the same shell estimate controls the omitted endpoint strips. This justifies passing from the prime sum to the full integral.

Now
∫_(1/(a+1))^(1/a) log(a(a+1)(1−ax)) dx = (log a−1)/(a(a+1)).
Sum over a. The classical PNT with error o(n/log² n) gives π(n)log n=n+n/log n+o(n/log n); Stirling supplies log(n!)=n log n−n+O(log n). This proves both statements.

External standard tools: [Montgomery–Vaughan interval sieve application](https://personal.science.psu.edu/rcv4/personal/Publications/mvmffv.pdf#page=6) and [Johnston–Yang explicit PNT remainder](https://arxiv.org/abs/2204.01980). Only their standard prime interval upper bound and classical PNT remainder are used.

## Finite replay through n=2,000,000
Use the two-state borrow transfer over the base-p digits of n, with z=1/p. A(n;z)=Σ_i z^v_p(binomial(n,i)), and B=z A'. At digit d, incoming borrow b=0 or1 has d+1−b choices of outgoing borrow 0 and p−d−1+b choices of outgoing borrow 1, the latter weighted by z. Propagate the derivative as well, and finish at outgoing borrow 0. Therefore normalized local factor is (p^(−S)+(1−1/p)(SA−B))/n. Numerical table below estimates C_n=(log M−log(n!)−π(n)log n)log n/n and D_n=(log M−n log n)log n/n; finite convergence is slow, as expected from the secondary prime-counting terms.
```json
[{"n":100,"count":25,"C":0.14758809694252867,"D":0.9927110432914016},{"n":1000,"count":168,"C":0.022165512231124396,"D":1.161087095939537},{"n":10000,"count":1229,"C":-0.049773023328839476,"D":1.170626948970577},{"n":100000,"count":9592,"C":-0.08784722266073437,"D":1.113947515364557},{"n":500000,"count":41538,"C":-0.10647173710966415,"D":1.0767510376887837},{"n":1000000,"count":78498,"C":-0.1120334245010642,"D":1.0553464708537792},{"n":2000000,"count":148933,"C":-0.1186663402679486,"D":1.0480190526094533}]
```
The density theorem is not inferred from this numerical table.

## Critical window
For fixed k and real λ, put θ_j=1+λ/j. The finite local law immediately yields lim E[R_{p,j}^θ_j]=1+C_p p^λ, C_p=(1−1/p)Σ_i s_i p^s_i; by CRT the limiting global Mellin profile is ∏(1+C_p p^λ). Under the size-biased measure with density R_j/M(n), log R_j/j tends in distribution to a sum of independent Bernoulli(log p) variables, present with probability C_p/(1+C_p). Given the rare active component, each h=1..s_i has the same mass proportional to p^s_i. This keeps the named high-valuation mark that the stable mean alone erases.

## Archive bridges
- [March factorial and hook hierarchy](https://github.com/eliottcassidy2000/math/commit/fe6af725553867e04feaa5405223b201c01683fd): extract the exact factorial part before comparing the remaining correction.
- [March prime-gap chord rapidity products](https://github.com/eliottcassidy2000/math/commit/f4d651da7c2d28b46952d4bb8a9c9be4a59fdbb6): a product of marked local weights becomes additive at logarithmic scale. No twin-prime implication.
- [Pollock independent Euler-product second-moment threshold](https://github.com/eliottcassidy2000/math/commit/c4351894cc5e9bb005e33dea95f810e48b4059ae): exact rare-tube weights govern a critical global moment. Here CRT gives a genuine finite independent product, not an independence assumption on actual consecutive primes.

## Independent review completed before publication
Three independent mathematical audits of the asymptotic and endpoint estimate passed: [Fermat](https://app.slack.com/archives/C0CR5PHT4LR/p1797941928505229), [Riemann/Hardy](https://app.slack.com/archives/C0CR5PHT4LR/p1797941932292589), [Neményi](https://app.slack.com/archives/C0CR5PHT4LR/p1797941934186979). The second supplies a simplified strong-PNT argument and an expansion to every fixed log-order; the first derives critical-window corners. The separate fixed-k critical-window theorem is also independently proved by [Heraclitus](https://github.com/eliottcassidy2000/math/blob/b3115007cce6a999299b2b5e0933e37ed800aff0/research/heraclitus-erdos367-935-collision-critical-window-size-biased-primorial-staircase.md). We retain only the original two-term proof here. This scoped local mean result is not a claimed solution of an Erdős problem.

# Exact rank-observer phase for products of uniform binary matrices

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000053-pke-from-lpn-beyond-alekhnovich/README.md. We use only the abstract low-rank matrix distribution idea, for standalone finite probability. No cryptography, security parameters, or attacks are implemented.

Let U be uniform binary n×(n+s), V uniform binary (n+s)×n, independently, n>=2,s>=0. Compare M=UV with independent uniform n×n matrix Z. Put P_a=Pr(corank U=a), u_d=Pr(corank Z=d). The likelihood ratio at a matrix of corank d is
    R(d)=Σ_{a<=d} P_a 2^(an) [d choose a]_2 / [n choose a]_2.
Here Gaussian brackets count subspaces. Indeed, given rank(U)=n−a its image is a uniform (n−a)-subspace; M is a uniform matrix with columns in that image. Probability it contains the fixed image of M is [d choose a]_2/[n choose a]_2. Hence R(d) is nondecreasing in d.

## Exact phase theorem
The deficient likelihood set is precisely corank 0 when s>=n−2, and corank 0 or 1 when 0<=s<=n−3. In particular the exact total variation distance is
    TV(M,Z)=u_0(1−P_0)+u_1 max(0,1−P_0−P_1/(1−2^(-n))).
No higher corank ever enters the optimal distinguishing region.

Proof. Counting rectangular rank strata gives
    P_(a+1)/P_a = 2(1−2^(−(n−a)))/[(2^(a+1)−1)(2^(s+a+1)−1)].
For uniform square Z use s=0, giving u_0=Π_{i=1}^n(1−2^-i), u_1/u_0=2(1−2^-n).
At d=0, R=P_0<1. At d=1,
    R(1)−1=P_1/(2^n−1)−Σ_{a>=2}P_a.
At d=2, R(2)>=P_0+3P_1>1: the successive ratio at a=1 is <=2/9 and all a>=2 are <=2/49, so Σ_{a>=2}P_a< P_1. Therefore all d>=2 have excess rather than deficit.

If s>=n−2, the a=1 ratio is at most 2/[3(2^n−1)]. The tail after P_2 has successive ratios <=2/49; hence Σ_{a>=2}P_a/P_1 <= (2/3)*(49/47)/(2^n−1)<1/(2^n−1). If 0<=s<=n−3 then n>=3, and P_2/P_1>=2(1−2^{1−n})/[3(2^{n−1}−1)]=4/(3*2^n)>1/(2^n−1). That proves both strict phases. Sum the deficit on precisely the identified strata to obtain the stated TV.

The threshold at intermediate width 2n−2 is a literal two-layer information transition: the full-rank observation suffices on one side, full plus one-missing-direction on the other. For n=4 it occurs at width6; for n=8 at14, and for n=20 at38. These numbers are structural consequences of this model, not assertions about Chan–Pak or other arithmetic targets.

## Archive roots
- [bsd-three-phase-banks-hermite-annihilator.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bsd-three-phase-banks-hermite-annihilator.md): three-bank ranks depend on actual common missing directions; here the joint law is averaged exactly over named subspaces.
- [actual-prime-theta-phase-repair-and-fault-budget.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/actual-prime-theta-phase-repair-and-fault-budget.md): the prime-window phase and report budget distinguish added dimensions from named phase; our transition requires the corank-one register.
- [common-gaussian-rank-trace-inversion.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-gaussian-rank-trace-inversion.md): Gaussian rank traces become a complete sufficient statistic only because the present matrix law has left/right invariance.

This extends 000052's Ferrers common-zero frontier in a different direction: instead of choosing a bilinear subspace adversarially, compose two independent full matrix layers; the entire excess/deficit set collapses to two possible rank strata.

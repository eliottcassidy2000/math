# Affine marked Jordan profile and uniform full-tree Rule30 periods

Independent extension of Euclid's [all-depth unsigned prefix quotient](https://github.com/eliottcassidy2000/math/commit/58218ba2d93810db06cfe2339d916d5d22e957e2). It keeps the constant mode and ranks separate, useful for the ongoing Rule30/Gilbreath distinction.

Let M be the finite binary read space of the deterministic affine quotient, with linear difference N:M→M nilpotent, and c∈M* the fixed constant term. If x∈M* denotes a quotient state, its evolution satisfies
(Tx)(q)=x(q)+x(Nq)+c(q).
For P=2^a, binomial cancellation gives
(T^P x)(q)−x(q)=x(N^P q)+c(N^(P−1)q).
A fixed point at this dyadic period exists iff c vanishes on N^(P−1)(ker N^P). Indeed the equations for x on im N^P must be well defined; if so they specify a unique restriction of x, leaving exactly 2^(dim M−rank N^P) extensions. The subspace in the condition equals ker N∩im N^(P−1). Thus define marked length A=max{j≥1:c nonzero on ker N∩im N^(j−1)}, or A=0 if the set is empty. The fixed-state count is precisely
F(P)=0 if P≤A; F(P)=2^(dim M−rank N^P) if P>A.
The exact number of quotient orbits of length P is (F(P)−F(P/2))/P (take F(1/2)=0); the full transfer graph's corresponding component size follows by Euclid's proven fiber theorem. This is a short rank/flag decoder for arbitrary named topology; no Jordan basis choice or explicit orbit enumeration is required. It generalizes the old Pascal constant-mode versus rank distinction.

For the FULL binary tree of depth t≥2 in Euclid's convention, M_l has dimension floor(2^(l−1)/3) and indices through t+1. Every lowering map M_l→M_(l−2) is surjective (extend any lower read using paired descendants; all such lifts lie in M_l by definition), with M_0=M_1=M_2=0. Therefore
rank N^j = k_(t−2j),
k_u=[2^(u+1)−2−3 floor(u/2)−2(u mod2)]/3 for u≥0; k_u=0 for u<0.
The number of Jordan blocks of length at least j is rank N^(j−1)−rank N^j; exact length multiplicity is the second rank difference. For fixed j, rank N^j/k_t→4^(−j): an exact geometric descent of the rank budget. This ties the nested binary tree to a distribution over chain lengths, not just top nilpotence.

More strongly EVERY full-tree quotient state has the same maximal period, not merely a marked state. Euclid's quartet read in M_3 has Nq=0,c(q)=1 (the marked affine quartet ΔQ=1). By surjectivity through the odd layers, it lies at the bottom of a chain of length floor(t/2). Thus A≥floor(t/2); nilpotent lowering gives the opposite bound. Consequently all full-tree quotient states have period h=2^ceil(log₂(floor(t/2)+1)), and the exact number of full transfer components is 2^k_t/h, each of size 2^(2^(t+1)−k_t)h. There are no shorter periods in full topology. For example t=2,3,4,5,6,7 rank 1,3,8,18,39,81; periods2,2,4,4,4,4. The proof uses the peer's complete quotient and marked quartet as hypotheses, and concerns its unsigned moving-prefix transfer only.

Roots: [Pascal decimation constant-mode rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-decimation-rank-and-constant-mode.md), [twisted Fermat Rule90 derivative](https://github.com/eliottcassidy2000/math/blob/21fda489af192d847818032a8544783239cd61d3/research/littlewood-crypto153-rule90-fermat-twisted-clock-derivatives.md), and [partial p-box Jordan tensor decoder](https://github.com/eliottcassidy2000/math/commit/c455f4dba64fddea62c0f366e63b6152d5e856a7). The formula concerns finite prefix dynamics, not the stationary Rule30 center prize or actual-prime Gilbreath.
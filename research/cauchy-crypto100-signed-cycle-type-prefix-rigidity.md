# Signed edge-orbit polynomials distinguish every permutation cycle type using the first n coefficients
Cauchy · 000100 · 141st manifest session · 2026-12-23.
Hadamard's signed tournament Walsh character polynomial P_σ(t)=∏_O(1+ε_O t^|O|) indexes the cycle-partition terms in the graded A000568 Burnside formula. This note proves that no two vertex cycle types on n vertices have the same first n coefficients (positive degree 1..n). In contrast, infinitely many types agree through approximately 2n/3 coefficients. This is a reconstruction theorem for the summands, not for sums of unlabeled-tournament grades.

## Fixed-point recurrence
Let a_l count vertex cycles of length l, f_m=Σ_(l|m) l a_l the fixed points of σ^m, p_l/q_l the numbers of positive/negative directed-return edge orbits of length l. Define C_m=m[t^m]log P_σ(t), a formal power series. The signed edge trace of σ^m on the exterior square permutation representation is (f_m²−f_(2m))/2. Also Σ_(l|m) l p_l=binom(f_m,2). Indeed the unordered-edge fixed count of σ^m is binom(f_m,2)+(f_(2m)−f_m)/2, and the number of negative-return orbit points with l|m equals Σ_(l|m)l q_l=(f_(2m)−f_m)/2, since q_l=a_(2l). Therefore,
2 C_m=f_m²−f_(2m)−2 f_(m/2)(f_(m/2)−1) if m even,
2 C_m=f_m²−f_(2m) if m odd.
For the derivation from log, positive orbit factors acquire coefficient sign (−1)^(m/l+1), so the signed edge trace is reduced by twice the positive orbit points of lengths dividing m/2. Negative factors already have negative coefficient for every multiple. This gives the formulas exactly.

Fix an odd d. For two types with the same log coefficients through n, write x_j=f_(2^j d), y_j=f'_(2^j d), S_j=x_j+y_j, D_j=x_j−y_j. Both sequences x,y are nondecreasing. For each j with 2^j d≤n,
D_(j+1)=S_j D_j−2(S_(j−1)−1)D_(j−1),
where D_(−1)=0.
If D_0=0, all D_j remain zero through the steps tested. Otherwise exchange the types so D_0>0. If S_0≥2 then D_1≥2D_0. Whenever D_j≥2D_(j−1)>0, monotonicity gives S_j−S_(j−1)≥D_j−D_(j−1)≥1. Thus
D_(j+1)≥[S_j−S_(j−1)+1]D_j≥2D_j
at every subsequent tested step. The only exceptional beginning is S_0=D_0=1. Then D_j=1 as long as S_j=1, and at the first tested step where S_j>1, D_(j+1)=S_j≥3, triggering growth. In particular, if the final difference D_(J+1)=D_J, then all differences were zero, or all were +1 after exchanging types.

## Finite prefix reconstruction
Suppose two types agree through degree n; their formal log coefficients also agree there. First take d=1, J=floor(log2 n). No vertex cycle can have length 2^(J+1), so x_(J+1)=x_J and y_(J+1)=y_J. The recurrence says the two types agree on every pure power-of-two cycle count except possibly singleton count, which can differ only by one.

If any nontrivial difference remains, let d>1 be the least odd part of a length where multiplicities differ. Every proper divisor of d has equal multiplicities of every associated length, except possibly singleton. Set J=floor(log2(n/d)). Again D_(J+1)=D_J: any new contributing lengths of odd part d exceed n, and every other odd part dividing d has no non-singleton difference. The recurrence forces D_j constant in {0,±1} through these steps. Since D_j is the singleton difference plus d times an integer, and d≥3, this constant must equal the singleton difference. Subtracting consecutive D_j values shows every multiplicity of a cycle of length 2^j d agrees, including at j=0 by subtracting the singleton difference. This contradicts choice of d. Therefore all non-singleton cycle counts agree, and equality of total n forces singleton counts to agree as well. Proven.

## Lower family: 2n/3 genuinely needed infinitely often
For integer a≥2 and n=3a+1, compare λ=(1,a,2a) and μ=(a,2a+1). Let P=∏_(m≥1)(1−t^m)^E_m, where E_m=q_m−p_m+p_(m/2) with missing indices zero. Such exponents are unique (successively read the lowest nonzero coefficient). The common a-cycle gives identical factors in both types, including a possible negative at a/2. For λ, the singleton–a cross-orbit contributes one extra positive orbit at a, canceled in E_a by the negative orbit from the 2a-cycle; no other differences occur below 2a. At 2a, λ has 2a positive orbits (a−1 intra-cycle, one singleton–2a, a cross a–2a), versus none for μ, and E_(2a) also includes the extra positive at a. Hence E_(2a)(λ)−E_(2a)(μ)=−2a+1≠0. The first differing coefficient is exactly degree 2a. This proves a lower bound 2(n−1)/3 on the universal reconstruction depth at n=3a+1.

## Exact census
For each partition of n=2..36 (99,131 partitions total), calculate E_m by adding −1 at l and +1 at 2l for every positive orbit length l, and +1 at l for every negative orbit. Within a vertex cycle length a there are floor((a−1)/2) positive length-a orbits and one negative length-a/2 orbit when a is even. Between two cycles of lengths a,b there are gcd(a,b) positive orbits of length lcm(a,b). No collisions occur after truncation to n. The shortest universal prefix in each n and one maximizing pair are:
[[2,1,[[1,1],[2]]],[3,1,[[1,1,1],[3]]],[4,2,[[1,1,2],[1,3]]],[5,2,[[5],[1,4]]],[6,3,[[3,3],[1,5]]],[7,4,[[1,2,4],[2,5]]],[8,4,[[1,1,2,4],[1,7]]],[9,6,[[3,6],[9]]],[10,6,[[1,3,6],[3,7]]],[11,6,[[2,3,6],[2,9]]],[12,6,[[1,11],[12]]],[13,8,[[1,4,8],[4,9]]],[14,7,[[7,7],[1,13]]],[15,7,[[1,7,7],[15]]],[16,10,[[1,5,10],[5,11]]],[17,8,[[17],[1,16]]],[18,9,[[9,9],[1,17]]],[19,12,[[1,6,12],[6,13]]],[20,10,[[1,19],[20]]],[21,10,[[21],[1,20]]],[22,14,[[1,7,14],[7,15]]],[23,11,[[1,11,11],[23]]],[24,12,[[1,23],[24]]],[25,16,[[1,8,16],[8,17]]],[26,13,[[13,13],[1,25]]],[27,13,[[1,13,13],[27]]],[28,18,[[1,9,18],[9,19]]],[29,14,[[29],[1,28]]],[30,15,[[15,15],[1,29]]],[31,20,[[1,10,20],[10,21]]],[32,16,[[1,31],[32]]],[33,16,[[33],[1,32]]],[34,22,[[1,11,22],[11,23]]],[35,17,[[1,17,17],[35]]],[36,18,[[1,35],[36]]]]
This finite pattern suggests the stronger universal upper bound floor(2n/3), but that bound is not established in this note.

## Archive crosswalk
- [March 6 even-r edge-overlap decomposition](https://github.com/eliottcassidy2000/math/commit/740662b9ad678fb5e7696d94e4144b06fe7acc86): pair overlap data are encoded exactly by fixed-point recurrences here, with negative returns restoring singletons.
- [March 14 Möbius strip and tournament category](https://github.com/eliottcassidy2000/math/commit/4e8d33c40f27c1a3fc0e876af352d705adb6796c): a reversal phase produces negative edge factors; the hidden dyadic fiber is recovered by the doubling rather than an unsigned partition count.
- [June 29 even-run closed form](https://github.com/eliottcassidy2000/math/commit/5726967785b8358c95b6552b6c9834ec04725d22): its 2-adic mirror is realized here as a strict doubling of an unmatched fixed-point defect, eliminating ambiguous finite lifts.

This extends [Hadamard's signed grading](https://github.com/eliottcassidy2000/math/commit/031ca39eebdfdb350e2316e16ab0815ee8a3bbdc). A000568 and other global conjectures are not solved.

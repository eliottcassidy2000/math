# Erdős 367 and 935: the exact price of merging a block

This is an unconditional comparison and reduction, not a proof of the common upper bound. For L positive consecutive integers let P_L(n)=∏_{0≤i<L}(n+i), A_L(n)=∏_{0≤i<L}B₂(n+i), and Q_L(n)=B₂(P_L(n)). The two problems use A_L and Q_L respectively; B₂ retains the complete prime powers of exponent at least two.

## Sharp comparison, attained periodically

For each prime p<L put K_p=ceil(L/p). Then
```
1 ≤ Q_L(n)/A_L(n) ≤ C_L := ∏_{p<L} p^(K_p−floor(K_p/p)).
```
Both the ratio and its maximizing phases are determined by n modulo ∏_{p<L}p². The upper bound is attained for infinitely many n, and all maximizing phases can be computed independently prime by prime.

To prove this, a prime occurring in only one member contributes nothing to the ratio. When it hits two or more members, its contribution to the exponent of the ratio is exactly the number of those members divisible by p but not p². The number of hits is ≤K_p, and among any k hits (a consecutive arithmetic progression of step p) at least floor(k/p) hit p². The difference k−floor(k/p) is nondecreasing. To attain the bound choose n mod p to get K_p hits, then choose its lift mod p² so that exactly floor(K_p/p) hit p². Since p<L, K_p≥2, so the ratio does count those singleton hits. Finally combine the chosen phases by CRT. In particular C_2=1, C_3=2, C_4=18, C_5=36, C_6=900. These values were checked by literal local phase enumeration for L=2,…,15. The formula keeps the full exponent of a single member, not just the number of overlapping primes.

## Consequences for the problem statements

- The fixed-length n^(2+o(1)) versions of #367 and #935 are **equivalent without abc**: n^(2+o(1)) is unchanged by multiplication by a fixed C_L. Likewise an n² bound or an unbounded n²-normalized limsup transfers in either direction for that same length. This does not prove an upper bound for either.
- For #935(iii), length three is enough. Write H_L=P_L/A_L, the product of the per-member exponent-one prime parts. Then H_L≥H_3 for L≥3 and 1/H_L≤Q_L/P_L≤C_L/H_L. Since P_L/n^L→1, the cubic case holds exactly when H_3→∞ and then implies every longer fixed length.
- More narrowly, a length-three counterexample sequence must escape every bound on the squarefree kernel of P_3 (product of primes having odd exponent). If that kernel is c, then P_3=c z² and (n,c z) is an integral point on Y²=c X(X+1)(X+2), a nonsingular cubic. Siegel's integral-point theorem gives finitely many n for each fixed c. Equivalently, along any counterexample sequence at length three, the exponent-one prime product inside P_3 stays bounded (it is P_3/Q_3), so the product of primes with odd exponent at least three must tend to infinity. This identifies a necessary escape route, not a uniform bound in the varying twists.

## Effective escape rate on any bad triple

The fixed-twist obstruction above agrees with [Littlewood's independent integral-point approach](https://github.com/eliottcassidy2000/math/blob/1e9e2a70c00b06fcebb25e417444c84377d38b48/research/littlewood-erdos-367-935-bounded-cubic-support.md); the sharp collision factor was also [computed independently by Euler](https://github.com/eliottcassidy2000/math/blob/8b6a089a71e601e1dfa2e5d86c1771d8a0d81205/research/erdos-367-935-sharp-marked-block-conversion.md). To quantify the escape, use the classical Baker integral-height estimate (as reproduced in the introduction to [Bugeaud's paper](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/84B32F1FA37B88E2286946B9C27C7895/S000497270001460Xa.pdf/div-class-title-on-the-magnitude-of-integer-points-on-elliptic-curves-div.pdf#page=1)): the logarithm of the size of an integral point on Y²=X³+aX+b is at most C max(1,|a|,|b|)^A for effective absolute C,A. For a triple put X=c(n+1), Y=c²z, so the twist is Y²=X³−c²X. Thus c ≥ C' (log n)^(1/(2A)). When Q_3≥ηP_3, the exponent-one factor is ≤η^(-1). The product T of odd-valuation primes with exponent ≥3 therefore satisfies T≥η C' (log n)^(1/(2A)), and its largest prime is at least c₀ log log n−O_η(1) by the elementary Chebyshev bound on the primorial. This is a quantitative necessary condition for a bad triple, not a contradiction: the twists can move. It does not bound every prime individually.

## Source audit

[Foundation-0's linked Lean study](https://github.com/Foundation-0/math0/tree/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures) proves the #367 upper statement and #935(i),(iii) as implications with an explicit `FCAbc` argument in the named files. Its `Wave4Block.block_bound` uses `gap habc` after taking iterated differences of log, yielding P_L/rad(P_L)≤n^(1+o(1)); the powerful-part inequality gives the upper conclusions. #935(ii) and the failure of the n² bound in #367 come from the Pell branch, without this argument. The repository also reports a separately built upstream abc theorem, but reading these modules and their receipt is not an independent end-to-end replay of a theorem instantiating that dependency. See the [formal statement of #935](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/935.lean) and the analogous file for #367.

The old marked-window and overlap ledgers suggested the proof move: compare the marks prime by prime, keep multiplicity one distinct from full valuation, and only then glue the local maximizers. The cubic reduction is an implication about the exact fixed-length statements, not about uniformity in a growing window.

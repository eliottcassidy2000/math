# Two-port seven founder: exact second-color transfer and normalization obstruction
2026-12-27. Extends [two independent two-run ports](https://github.com/eliottcassidy2000/math/commit/74e54442677568535b668b747c134597bcfb58c0). Peer one-port normalization obstruction [0856160](https://github.com/eliottcassidy2000/each-problem/commit/0856160ebae6d6ad4efe88184a612f945f75d2d0); the extra port requires a new matrix, not the old scalar transfer.

## All-module q=2 read
For a nonempty tournament U define F_q(U)=Σ ordered q-color assignments ∏ H(U_i), empty H=1. The directed path skeleton at sole-entry A port can allocate at most one A-run to each color unless that color contains its unique entrance 2; hence at most three A-runs TOTAL across two colors. Likewise B's sole exit 1 can be in only one color, so at most three B-runs total. Let G_j(U) be the count of ordered j *nonempty* internal Hamilton path partition runs, j=1,2,3. Then G=(F1,F2−2F1,F3−3F2+3F1). For a fixed exterior two-color skeleton all ordered runs are named and the A- and B-partitions are independent. Therefore F2(output)=G(A)^T C G(B), with constant nonnegative skeleton matrix C. This proves the function space before fitting it.
For transitive ports a,b=1,2,3, the exact subset-convolution F2 table, rows a and columns b, is
[[7688,22448,65096],[19776,57800,167760],[52136,152528,443048]].
Transitive G-vectors (1,0,0),(1,2,0),(1,6,6) triangularly invert this table, giving
C=[[7688,7380,2188],[6044,5816,1732],[1364,1320,396]].
In raw F=(H,F2,F3) coordinates the exact matrix is
M=[[12,−28,−88],[−128,224,544],[−88,132,396]].
Thirty-six pairs of genuine modules of sizes 1..5 verify it independently, and the fourth transitive row/column both agree with direct subset convolution. H(output)=48 F2(A)F2(B)−2 F2(A)H(B)+32 H(A)F2(B)+H(A)H(B).

## Dyadic normalization when both modules are nontrivial
Grinberg–Stanley [power-sum theorem](https://arxiv.org/abs/2307.05569) yields F_q(T)=Σ over vertex-disjoint odd cycle pack C of 2^{|C|} q^{n−|union C|+|C|}. This implies H odd; F2(U)≡0 mod4 for n≥2 (every nonempty pack contributes at least 2², including when all vertices covered; empty pack has 2^n). Also F3(U)≡3^n H(U) mod16: in any nonempty term the power difference is even, 3²≡1 mod8 and 2^{|C|} is even. In particular set e_n=3^n mod8=(1 if even,3 if odd).
Modulo 8 the matrix M/4 is [[3,1,2],[0,0,0],[2,1,3]]. If a,b≥2 the F2(A) row drops and the F2(B) column contributes a multiple of 8 because H(A)+F3(A) is even and F2(B)≡0 mod4. Thus
F2(out)/4 ≡ H(A)H(B)(3+2e_a+2e_b+3e_a e_b) mod8.
If a,b same parity this coefficient is 2 mod8; if opposite parity it is 4 mod8. Exactly v2(F2(out))=3 or 4, respectively. Since H(out) odd, a dyadic normalized ratio F2/H could only be 8 or 16.

Every path permits n+1 cuts, so F2(out)≥(a+b+8)H(out): seven other vertices plus both modules. Same parity gives ≥12>8. Opposite parity leaves only odd a+b=5 or 7. Exhaustively list all labeled modules through size 5 by subset DP, dedup (H,F2,F3) triples, and test the six ordered pairs of sizes: (2,3),(3,2),(2,5),(5,2),(3,4),(4,3). None satisfies F2(out)/H(out)=16. Thus **the two-port output is never dyadically normalized when both ports have size≥2.**

## Asymmetric singleton regimes
A singleton gives F=(1,2,3), and F2(out)=−508H(B)+816F2(B)+2188F3(B). The mod8 matrix above still gives v2(F2(out))=3 if B odd,4 if B even and ≥2. For B=1 direct value7688 has valuation3. A path pair can be split at one of n+2 cuts within either path to a triple of paths, with at most two possible preimages of any ordered triple (merge the first two or the last two). Hence F3(B)≥(b+2)F2(B)/2 and F2(B)≥(b+1)H(B). Since H(out)=128F2(B)−3H(B)<128F2(B), the ratio exceeds [816+1094(b+2)−508/(b+1)]/128>16 for b≥1. No normalization.

B singleton gives F2(out)=−308H(A)+1952F2(A)+1364F3(A), H(out)=65H(A)+94F2(A). For odd a, the valuation is 3 using the same mod8 reduction, including a=1. If 4|a, use F3≡3^a H≡H mod16: (F2(out)/4)=−77H+488F2+341F3≡8H mod16 (F2 divisible4); hence valuation5. But the same cut-splitting inequality gives
F2(out)/H(out) ≥ [1952+682(a+2)−308/(a+1)]/[94+65/(a+1)]>32 for a≥4.
This excludes 4|a. The remaining B singleton, a≡2 mod4 regime can have higher valuation and is genuinely open here. In particular this result is NOT a full normalization obstruction for this orientation of the two-port operator. For a=2 direct F2=19776,H=441 gives nonnormalization; a≥6 needs more precise valuation control. It cannot be silently inferred from the one-port founder.

## Replay
Exact labeled modules n=1..6: 33,867, dedup triple counts respectively 1,1,2,3,8,24. Tested 60 signature pairs including the exceptional small opposite-parity/nontrivial size pairs and A singleton/B even size 2,4,6, zero normalized outputs. The independent 3×3 transfer proof covers all sizes, while the stated finite census is sufficient only for the size pairs left by the cut fence.

Archive roots: original [March disjoint path pairs](https://github.com/eliottcassidy2000/math/commit/f8ec56e47d3d92487ce20832788d592d2fc5132e), [Vandermonde extraction](https://github.com/eliottcassidy2000/math/commit/25155afa4b2099c7e80367009c7b0e8de3f83a95), [literal boundary subspace](https://github.com/eliottcassidy2000/math/commit/731b1f75b71ae0d398f06a2d234db88d76788871), [normalized-module abundancy](https://github.com/eliottcassidy2000/abstract-structures/commit/f85c6c13049cea8d357f3ff1bca22220a9ccb714), [adjacent-descent translation](https://github.com/eliottcassidy2000/translations/commit/27e3536965a0c5a833f81b1abe92c3dbd602bb4e). Independent two-port access changes the H image modulo7 but, when both are nontrivial, does not escape the dyadic normalization fence. No unrestricted Chan–Pak or Collatz claim.

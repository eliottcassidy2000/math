# Dense three-block self-converse sector: an exact prime-divisor cutoff
Session 063. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000063-lpn-lwe-reduction-toolkit/README.md) only; independent pure algebra. Continues [fixed-defect triple-sector work](https://github.com/eliottcassidy2000/math/commit/0a92efb0081b6f3b1ce511ee21c2c027bdfd079f).

In an anti-Burnside half-partition into exactly three positive odd blocks a,b,c, m=a+b+c is odd. Apart from the common additive offset m+3epsilon, the edge-orbit count is twice G=gcd(a,b)+gcd(b,c)+gcd(c,a). The following gives its exact maximum and unique maximizing unordered triple.

**Theorem.** If 3|m, Gmax=m with (a,b,c)=(m/3,m/3,m/3). Otherwise let p be the least prime divisor of m congruent to 1 mod4 (infinity if none) and q the least prime divisor congruent to 3 mod4 (infinity if none). Put u=q if q<3p, else u=p, with the obvious choice if either absent. Let g=m/u, c0=1 if u≡3 mod4, c0=3 if u≡1 mod4, and x=(u−c0)/2. Then the unique maximizing unordered triple is
(gx,gx,g c0), Gmax=g(x+2)=(m+(4−c0)g)/2.
Thus the competing arithmetic prices are 3/q and 1/p, not simply the smallest prime factor.

## Proof
If 3|m, gcd(a,b)≤(a+b)/2 with equality iff a=b, so G≤m and equality uniquely at equal blocks.
Otherwise fix their global gcd g and write a'=a/g etc. Put X=gcd(a',b'), Y=gcd(b',c'), Z=gcd(c',a'). These are pairwise coprime odd numbers because the global gcd is1. Write normalized blocks as XZ A, XY B, YZ C with positive odd multipliers. With u=m/g,
u≥XY+YZ+ZX≥2(X+Y+Z)−3
because the difference is Σ(X−1)(Y−1)≥0. Since X+Y+Z odd, its maximum permitted by this inequality is (u+3)/2 if u≡3 mod4, or (u+1)/2 if u≡1 mod4. Both bounds attained by (x,x,c0): gcd(x,c0)=1 because 3∤u, and c0 is1 or3. Uniqueness: for u≡3 mod4 all inequalities must be equalities, forcing at most one of X,Y,Z>1 and multipliers all1. For u≡1 mod4 the available slack is2, whereas each positive (X−1)(Y−1) is at least4. Thus again at most one pair gcd>1, and the slack2 must be placed in the third normalized block (if X=Y=Z=1 this is the same unordered triple). No other normalized maximizing triple exists.

Optimize over divisors u≥3 of m. The bound is m/2 plus m/2 times either 3/u or 1/u. Among divisors congruent3 mod4, the smallest is the least prime q≡3 mod4. Among divisors congruent1 mod4, any composite made entirely of 3-mod4 factors has value u≥q² and cannot beat 3/q. Any divisor containing a 1-mod4 prime is ≥p. Hence exactly p and q compete, with no tie since q=3p would be composite. This proves the formula and uniqueness.

## Two-block and numerical echoes
For m even and exactly two odd half-blocks, maximizing gcd(a,b)=gcd(a,m) gives the odd part of m, denoted q0. If m=2^t q0, all optimal pairs are q0 times positive odd pairs summing to 2^t; their gcd is 1, so there are 2^(t−2) unordered pairs for t≥2 and one when t=1.
At three blocks the prime m=5 gives (1,1,3), G=3; m=7 gives (1,3,3), G=5. Thus the small 3→5 transition here is a sharp extremal law, and for a composite such as m=5·7, the 7-factor wins even though 5 is smaller. For m=5·19 the 5-factor wins (19>15). These are independent numerical echoes of the archive's 3→5 Moore, Pythagorean and pentagon transition, not a claim those geometries are equivalent.

Exhaustive sorted triples for every odd m=3,...,401 (230,639 checks) match both the value and uniqueness exactly. The proof is symbolic and has no finite cutoff.

Roots: [two-rail center gluing](https://github.com/eliottcassidy2000/math/blob/main/research/euler-self-converse-tournament-two-rail-gluing.md), [folded binary matrix and ratio maximum](https://github.com/eliottcassidy2000/math/blob/main/research/self-converse-tournament-folded-binary-matrix-and-ratio-max.md), [converse defect first correction](https://github.com/eliottcassidy2000/math/blob/main/research/self-converse-signed-cycle-first-correction.md). The peer's primewise intersubjective divisor-cost model is mirrored here by three pair gcds constrained by a common total; the exact mod-4 weighted prime choice is new, and does not settle a prime-gap conjecture.

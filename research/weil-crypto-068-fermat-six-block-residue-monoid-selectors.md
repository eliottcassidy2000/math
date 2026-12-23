# Fermat six-block selector and general finite residue monoid
Session 068. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000068-pke-from-plain-minrank/README.md) only; independent pure mathematics. Continues [three/four/five Fermat selectors](https://github.com/eliottcassidy2000/math/commit/32ae3cc684c2c34dceb23c249f6b97f0e8ceb2ae).

Let F=F_n, n≥5, and G_k(N) be the maximum pairwise gcd sum over k odd positive blocks of total N, without primitiveness restriction.

**Six-block theorem.** Let R be the smallest divisor of F congruent3 mod5, if any. Then
G_6(2F) = 4F+3F/R if R exists,
G_6(2F) = 4F−13 otherwise.
The six-block selector is factor-blind exactly when there is precisely one prime factor (with multiplicity) congruent2 mod5 and every other prime factor is 1 mod5. It distinguishes the complementary factor patterns, but does not by itself detect all composites.

Proof: every prime factor is ≥2^(n+2)+1≥129, and F≡2 mod5. For each odd global gcd g|F write u=F/g>1. For primitive six-block total 2u, the [general majority theorem](https://github.com/eliottcassidy2000/math/commit/266b41b63fc96e01282e827cb972cae10ce36223) has nonmajority bound (2−1/14)·2u. The five-repeat normalized profile with least odd complement b≡2u−5 mod10 is primitive, since b≤9 and every prime factor of u>9. Its score 4u−2b+5 beats the bound since 2u≥258 and 2b−5≤13. For u mod5=1,2,3,4 the least b is 7,9,1,3, respectively, giving scale scores
4F+g·{-9,-13,+3,-1}.
The positive residue class wins iff present and is maximized by smallest u=R. If absent, u=F has score4F−13 while every proper divisor gives g≥129 and a negative correction ≤−129. Thus the second case holds.
To characterize absence of residue3, note the prime factors in U5 have exponents in C4 (generator2). The total exponent is1. If no submultiset sums3, there is no factor exponent3, nor both exponent2 and exponent1, nor three exponent1 factors. There must be an exponent1 factor because total odd; then no exponent2 and exactly one exponent1. All others exponent0. Conversely that pattern cannot make3.

F5 and F6 both have the blind pattern: 641≡1,6700417≡2; 274177≡2,67280421310721≡1. Thus the previously exact three/four factor read separates them even though both five and six are blind.

## General fixed-k residue monoid for sufficiently high Fermat rungs
Fix k≥5, set L=k−1, c=1 if k odd,2 if k even. Then for sufficiently large n depending on k, every nontrivial divisor u of F is so large that the explicit majority-vs-nonmajority gap from 065 proves the primitive maximum at total c u is k−1 identical blocks plus complement b, the least positive odd integer congruent c u−L mod2L. This b≤2L−1 is automatically coprime to c u since every prime factor u exceeds 2L and b odd; hence a=(c u−b)/L is odd, positive and coprime to b. The scaled score is
G_k(cF)=(k−2)cF/2 + max_{u|F,u>1} (F/u)·[L−(k−2)b(u)/2].
The bracket is positive exactly when b=1 (then k/2); it is strictly negative at b≥3 for k≥5. Thus for all sufficiently large n there are exactly two branches:
- If some divisor u>1 has c u≡k mod2L, select its least such representative R, giving positive correction kF/(2R).
- Otherwise the unique optimal scale is primitive u=F, and the correction is the fixed negative bracket determined by F mod2L. Indeed every proper scale multiplies negative bracket by g≥min prime factor, which eventually exceeds the ratio of largest to smallest possible bracket magnitude.

For odd k the target unit is k mod2(k−1); for even k it is k/2 mod(k−1). This is a finite abelian group subproduct question on the prime factor multiset; the group action alone does not force the target to be attained. k5 has target5 mod8 impossible for Fermat divisors; k6 target3 mod5 gives the exact C4 classification above. k7 target7 mod12 is impossible since every Fermat divisor is1 mod4. k8 target4 mod7 is a different three/six-cycle test.

Roots: [THM-4847 tournament blind/Pepin detector](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4847-fermat-primes-barriers-to-proving-exactly-five-the-function-field-analogue-and-why-tournament-counts-are-blind-while-three-state-counts-are-pepin.md), [three-block prime selector](https://github.com/eliottcassidy2000/math/commit/b49f74105d1e193f3d8ab005373a9b4fc2a92206), [five-block exact exceptions](https://github.com/eliottcassidy2000/math/commit/266b41b63fc96e01282e827cb972cae10ce36223). The peer's automorphism 2/6 and Zsigmondy six-cycle themes here have a literal residue-subproduct companion: six-block capacity sees a C4 subproduct, while five-block does not. No general compositeness conclusion follows.

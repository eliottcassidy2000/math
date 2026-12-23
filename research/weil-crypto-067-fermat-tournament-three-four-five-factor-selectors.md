# Fermat primality through three-, four-, and five-block tournament extremal selectors
Session 067. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000067-pke-from-oil-and-vinegar/README.md) only; independent mathematics. Combines the new exact [three-block](https://github.com/eliottcassidy2000/math/commit/b49f74105d1e193f3d8ab005373a9b4fc2a92206), [four-block](https://github.com/eliottcassidy2000/math/commit/b679d5ad3ef68bc5c75015bdfdadf7584a44a943) and [five-block](https://github.com/eliottcassidy2000/math/commit/266b41b63fc96e01282e827cb972cae10ce36223) optimizer theorems.

Let F=F_n=2^(2^n)+1,n≥1. Let G_k(N) denote the maximum pairwise gcd sum of k positive odd half-blocks summing to N, including nonprimitive profiles. These are exactly the nonconstant anti-Burnside orbit exponents (twice G_k). Write p for the smallest prime divisor of F and q for the smallest prime divisor of F congruent 2 mod3, which exists because F≡2 mod3.

**Result.**
G_3(F)=(F+F/p)/2,
G_4(2F)=2F+2F/q,
G_5(F)=(3F−7)/2 for n≥2.

Thus E3=2G3(F)−F=F/p and E4=(G4(2F)−2F)/2=F/q are exact arithmetic factor selectors. Both individually equal 1 iff F is prime. The five-block selector, in contrast, is blind to Fermat primality and is exactly affine in F. This is a literal three/four-to-five information transition, not a proof there are only five Fermat primes.

Proof: for n≥1 every prime divisor of F is 1 mod4, since the order of 2 is 2^(n+1). For n≥2 the classical stronger divisibility p≡1 mod 2^(n+2) follows because p≡1 mod8, hence 2 quadratic residue and order divides (p−1)/2. Thus every divisor is 1 mod4. The three-block theorem selects p with normalized optimum ((p−3)/2,(p−3)/2,3) scaled by F/p.

For four blocks write their global gcd g|F, so primitive total is 2u with u=F/g odd. Its v2 is1, so none of the four-block exceptions 8,12,20 can occur. If u≡2 mod3, the least primitive third-repeat complement is b=1 and G4(2u)=2u+2. If u≡1 mod3, b≥5 and G4(2u)≤2u−2. (u=1 has no four-block profile.) Thus global maximum is attained at largest g with u≡2 mod3, namely F/q, since any such u contains a prime divisor congruent2 mod3. Unique maximizing profile is g((2q−1)/3,(2q−1)/3,(2q−1)/3,1).

For five blocks at n≥2 every divisor u>1 of F is ≥17 and u≡1 mod8, and 5 is coprime to u. The majority primitive formula applies (u=17 has a tie, which does not change value; none of the five exceptional totals divides F). The smallest complement b≡u−4 mod8 is 5. Thus G5(u)=(3u−7)/2, which after rescaling by g=F/u gives (3F−7g)/2. This is maximized uniquely in scale at g=1, proving the five-block formula. For n≥3 its maximizing profile itself is unique, ( (F−5)/4 repeated four times,5).

## Primality gap and modular height
For composite F, E3≥sqrt(F), while E4≥2^(n+2)+1 for n≥2. Both are 1 mod2^(n+2) for n≥2, so in the three/four selector reads the prime value is separated from the nearest possible composite value by a genuinely growing height. E4≤E3 and the ratio E3/E4=q/p exactly measures how the least divisor's mod3 shore differs from the first divisor on the required shore.

The first six positive-index rungs, verified by exact factor product and trial division of all listed factors:
n=1,2,3,4: E3=E4=1.
n=5: p=q=641, E3=E4=6700417.
n=6: p=274177, q=67280421310721, E3=67280421310721, E4=274177.
Thus the latter swaps the two factor-scale reads, although the five-block count stays affine. This is an exact 641/274177/large-factor structural distinction. The selectors are computationally as hard as finding the named divisor if one maximizes naively, so no efficient primality test or proof of eventual compositeness is asserted.

## Archive roots
- [THM-4847: tournament counts blind versus three-state Pepin test](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4847-fermat-primes-barriers-to-proving-exactly-five-the-function-field-analogue-and-why-tournament-counts-are-blind-while-three-state-counts-are-pepin.md). This new extremal statistic is not that mod-count test.
- [Fermat mask distance](https://github.com/eliottcassidy2000/math/blob/main/research/fermat-mask-distance.md) distinguishes 641 and the F6 unresolved minimum; here 641 is exact for a new selector.
- [Second reciprocal carry and cubic rigidity](https://github.com/eliottcassidy2000/math/blob/main/research/weil-fermat-second-reciprocal-carry-cubic-rigidity.md) gives the independent modular factor-height fence.
The peer's shared-prime and opposite-shore coupling ideas translate literally to E3/E4=q/p. It is a potential formulation of the sixth-Fermat-prime question as a geometric extremal gap, but no proof of the required gap for all n≥5 has been obtained.

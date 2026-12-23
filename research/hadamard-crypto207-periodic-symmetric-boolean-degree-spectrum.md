# Exact degree census of circular periodic Boolean weight rules

2026-12-23. Rotation 207, independent Pascal/finite-difference combinatorics inspired by the modulo-3 counting overview. We study exact symmetric Boolean functions of Hamming weight, not correlation, approximate computation, or cryptographic hardness.

Fix positive integers m,n with n>=m-1. Choose any binary periodic word f on Z/m, and let F(x)=f(sum_i x_i mod m) on {0,1}^n. Write m=t b, t=2^a, b odd, M=m-t. Define the degree of the zero function as 0 for this census (both constants count at 0).

**Theorem.** Among all 2^m periodic words, the exact degrees are
- degree0: 2 words;
- degree j=1,...,t-1: 2^j words;
- degree n-j, j=0,...,M-1: 2^(m-1-j) words;
- every other degree: zero.
If m is a power of two, the last family is empty. If m is odd and >1, every nonconstant word has degree in [n-m+2,n]. The only low-degree words surviving the cutoff are precisely those of period dividing t.

## One circular Pascal clock
The coefficient of every degree-d squarefree monomial in the algebraic normal form is
a_d=sum_{i=0}^d binom(d,i) f(i) mod2.
This follows by Boolean Möbius inversion, or by evaluating at all supports of size d. Let S be the cyclic shift of the physical m-bit word and T=I+S. Then a_d=(T^d f)_0 is a single marked site of the same circular XOR-difference trajectory. Its first m outputs are an invertible read of the m-bit word: each a_d for d<m has coefficient1 on f(d) and uses only earlier sites. This is the literal Pascal triangular matrix.

The shift basis makes the characteristic and minimal polynomial of S both x^m-1. For T replace x by x+1:
(x+1)^m-1 = ((x+1)^b-1)^t = x^t R(x),
R monic of degree M with R(0)=1. Therefore the vector space splits into a nilpotent summand ker T^t of dimension t and an invertible summand annihilated by R of dimension M. This is the elementary coprime polynomial decomposition, with dimensions from the cyclic basis. Since T^t=I+S^t in binary arithmetic, the nilpotent summand is exactly the words of period dividing t. Its coefficients after index t-1 vanish. Those first t coefficients are free by the triangular inversion, hence the first two low-degree counts.

On the invertible summand, any M consecutive marked coefficients are a basis of linear reads. Indeed the order-M recurrence from R has nonzero trailing and leading coefficients, so M consecutive zeros propagate both forward and backward throughout the coefficient sequence. The original first m reads are injective, so the vector was zero. The map from this M-dimensional summand to M consecutive coefficients is consequently an isomorphism. For n>=m-1, the final M coefficients occur at indices >=t; they do not see the nilpotent part. To have degree n-j, the last j of these coefficients are zero and the preceding one is marked1, leaving M-j-1 free bits; all t low bits are unconstrained. This gives exactly 2^(m-1-j) choices. If the final M coefficients all vanish, the invertible part is zero. The high and low intervals do not overlap. This proves the complete census.

## Modulo three exact digits and 64 phase example
For m=3 and residue indicator f(i)=1[i=r mod3], use F4 with omega^3=1. For d>=1, binomial transform gives
a_d=omega^(2d-r)+omega^(d-2r).
This equals zero precisely when d≡2r mod3, and equals1 otherwise. Hence each exact modulo-three indicator has degree n except on one residue class of n, where it has degree n-1 (n>=2). This describes exact degree, not best approximate correlation.

At m=6, t=2 and M=4. The 64 periodic patterns split into 32,16,8,4 at degrees n,n-1,n-2,n-3 and low-degree bins2,2 at degrees0,1. Thus 60 are genuinely high-order when n>=5, with four low-order patterns exactly the words of period dividing2. At m=8 all256 patterns are degrees <=7 regardless of n. This is a concrete odd/even period distinction, not a claim that the 64 tournament tilings are those words.

Verification: all periodic words of lengths m=1,...,12 and n=m-1,...,m+5 checked by physical circular XOR updates, totaling57,330 exact degree comparisons. Degree multiplicities match every case.

## Roots
- Erdős/Fermat Mersenne and Fermat spatial/temporal norm clock: https://github.com/eliottcassidy2000/math/commit/e990faef44dd0fe8cdd5c07db21b188a27d54e62 and https://github.com/eliottcassidy2000/math/commit/ac22808c120399f8c25fa9a428834c8357dedc8d — periodic T=1+S spectra now give exact symmetric polynomial degree bins via a marked site.
- Neményi centered gluing of the two norm shores: https://github.com/eliottcassidy2000/math/commit/f2273538dfa330510ca3f4be094dce6f1db5d741 — factor gluing separates nilpotent and invertible parts.
- Previous dyadic unitriangular commutator root: https://github.com/eliottcassidy2000/math/commit/20a32f020bf760a0b559375e414c44c7d35f4352 — in both cases binary refinements expose an exact depth filtration, but the finite periodic word is not an ordinary group tower.
- Previous affine-star Pfaffian classifier: https://github.com/eliottcassidy2000/math/commit/a1e660836836ad37859d39f0d1a57542dcfa883a — characteristic-two finite differences can be an exact read rather than a heuristic.

Scope: exact polynomial degrees of symmetric periodic weight rules only. No correlation bound, approximate circuit, or security claim.

# The eventual {6,7} tail of pi: a logarithmic-height target and exact finite-wheel comparison
2026-12-22. Proof reductions and obstructions, not a proof of the digit conjecture.

## The two supplied manuscripts

I read the public LaTeX source of both:
* [Barez, Mahler's classification in the algebraic closure of the field of E-values](https://hexagonmath.org/2612.05855v1): simultaneous Pade construction chooses a stable maximal-slope lattice, then uses an integral exterior product of the approximation subspace with polynomial multiples. It claims w_n <= (4m-2)n-1 for a transcendental number of degree m over the rational broad E-value field, with a sharper type bound.
* [Barez, The digits of e and finite automata](https://hexagonmath.org/2612.05926v1): weighted Pade box constraints, multiprojective product theorem and finite-place divisibility for repeated blocks whose endpoints are at LINEAR distance in the block length. Its appendix proposes an E-value subspace theorem. Both contributions are marked primarily AI-generated with no parts checked by a human; I treat the assertions as proposed, not independently established. In particular the E-value hypothesis has not been shown for pi merely because exp(i*pi)=-1.

Three archive mechanisms actually used:
* [March tournaments at infinity as Cantor space](https://github.com/eliottcassidy2000/math/commit/cd9c864756b4b9eab4d7d2c0bb6d3661c7c84a12): distinguish the generic infinite binary object from the behavior of one named object.
* [August ternary-Cantor Bessel--Cartier residual exclusion](https://github.com/eliottcassidy2000/math/commit/0a19129982f42998dfb6f742a7db22308d2fd1de): a digit language can close a whole chamber when a genuine local algebraic invariant survives every extension.
* [June signed Fourier corrections at harmonics of a test speed](https://github.com/eliottcassidy2000/math/commit/b6e6a1e1f65b323fa0141d86af4305278a6f1633): retain the actual harmonic and bound each tail, rather than use raw equidistribution rhetoric.

## 1. A specific target for pi: lacunary pair separation at logarithmic height

For irrational x define
    D_N(x)=min_{0<=u<v<=N} ||(10^v-10^u)x||,
    beta(x)=limsup_N [-log D_N(x)]/log N.
Here || || is distance to the nearest integer. For an eventual two-digit 6/7 tail, after its finite prefix all decimal shifts lie in the thin interval [2/3,7/9]. Among 2^n+1 consecutive shifts after that prefix two begin with an identical n-digit word, by the pigeonhole principle. Their tail difference is <=10^(-n)/9. Thus
    beta(x) >= log_2(10) = 3.321928...
for EVERY such irrational x. Indeed N<=N0+2^n and the residual cannot be zero by irrationality. Consequently any proof of beta(pi)<log_2(10) proves the requested digit assertion. This is a precise, much weaker target than normality, and specifically a two-height lower-bound problem.

It also diagnoses the difference from the second preprint: with X≈10^V the pair height, an n-bit repetition at V<=2^n supplies residual O((log X)^(-log_2 10)), NOT X^(-epsilon) for a fixed epsilon. Thus the linear-position repetition construction in that manuscript cannot be applied to arbitrary binary digit tails, even if its proposed subspace theorem and an extension to pi were granted. The genuinely new proof obligation is separation at logarithmic height.

## 2. Exact typical benchmark on each side

For Lebesgue-a.e. x, beta(x)=2. Upper: for each pair u<v<=N, the measure of ||(10^v-10^u)x||<N^(-2-epsilon) modulo 1 is exactly 2N^(-2-epsilon); union over <=N^2 pairs and use dyadic N plus Borel--Cantelli. Lower: the decimal digits of a uniform Lebesgue point are iid uniform. Partition its first N digits into disjoint blocks of length n=floor((2-epsilon)log_10 N), yielding M=floor(N/n) independent uniform words on 10^n symbols. Probability of no duplicate is <=exp(-M(M-1)/(2*10^n)), summable along dyadic N. A duplicate gives residual <=10^-n. Let epsilon decrease through rationals.

For a.e. x under the equal-weight Bernoulli measure on the {6,7} Cantor set, beta(x)=2 log_2 10. For the upper, two shifted binary words of length n agree with probability exactly 2^-n, whether disjoint or overlapping (an overlap at distance v gives n independent equality constraints, or period v on n+v bits). Union bound at n=ceil((2+epsilon)log_2 N) and Borel--Cantelli. If their first differing digit is at position n+1, the tail difference is at least (8/9)10^(-n-1), since the subsequent differences are in {-1,0,1}. The shifts lie in an interval of length 1/9 so circular distance is ordinary distance. This proves the upper for beta. The disjoint-block birthday bound with alphabet size 2 proves the matching lower. Both measures' almost-sure statements are elementary and do not say that pi is a typical point.

Thus the separation exponent provides a strict numerical target (2 versus at least 3.322) not equivalent to demanding normality. The specific constants are not generic randomness rhetoric: they come from the exact number of possible words and from a no-cancellation digit geometry.

## 3. Strong all-degree Diophantine control is compatible with the forbidden digit tail

Let K={sum_{j>=1} (6+epsilon_j)10^-j: epsilon_j in {0,1}}. This is the self-similar set generated by two separated affine contractions of ratio 1/10, dimension s=log_10 2. Its natural measure is normalized s-dimensional Hausdorff measure. Applying Kleinbock--Lindenstrauss--Weiss, [On fractal measures and Diophantine approximation](https://people.brandeis.edu/~kleinboc/Pub/friendly.pdf), Theorems 2.3, 2.1(b) and Proposition 7.10, gives w_n(x)=n for every n for almost every x in K: the measure is absolutely decaying Federer, the Veronese map is nonsingular and n-nondegenerate, its pushforward is friendly/extremal, and dual transference gives the stated polynomial exponent. Intersection over n is countable. Thus K contains a full-dimensional set of transcendental S-numbers of optimal type 1 and irrationality exponent 2. Also the same Bernoulli words almost surely contain every finite word over 6/7, so their subword complexity is 2^n, in particular superlinear and nonautomatic. These are explicit compatibility witnesses for even the strongest usual conclusions of the two proposed papers, not examples about pi itself. Metric extremality and finite-automaton exclusion alone cannot resolve the restricted alphabet question.

## 4. Quantitative finite-wheel transfer, including mixed 2/5-adic carry

A block of L independent 6/7 digits is X_L=6(10^L-1)/9+sum_{j=0}^{L-1} epsilon_j 10^j (the first term means the integer 6*repunit). Let m>=2 be coprime to 10. Its Fourier coefficient for frequency t mod m has absolute value
    |hat mu_L(t)|=prod_{j=0}^{L-1} |cos(pi*t*10^j/m)|.
For t nonzero, every block of r=ceil(log_10 m)+1 consecutive factors has a circular distance ||t*10^j/m||>=1/11. Otherwise two successive distances both strictly below 1/11 force the next to be ten times the preceding one: the alternative wrap would need the preceding distance at least 1/11. The initial distance in any block is >=1/m, contradiction after r-1 steps. Put c=cos(pi/11)<1. Then
    |hat mu_L(t)|<=c^floor(L/r)
and, by finite Fourier inversion,
    max_a |m Pr(X_L=a mod m)-1| <= (m-1)c^floor(L/r).
In particular all residues occur for L=O((log m)^2), uniformly over composite odd wheels coprime to 10. At m=11, t=1 gives all distances=1/11; the per-factor threshold is sharp. This is a quantitative common CRT-register statement, not just separate prime-by-prime reachability.

For Q=2^a 5^b m, set d=max(a,b). The last d digits determine the 2/5-primary residue. If two binary choices first differ at the jth least significant position, their difference has exactly v_2=j and v_5=j, since higher positions are divisible by 10^(j+1). Therefore the 2^d suffixes are all distinct modulo 2^a5^b; if a>=b the 2^a-projection is a bijection, if b>=a the 5^b-projection is injective. Conditional on any of these named suffixes, the preceding L-d digits give every m-residue once the same mixing bound applies, because multiplication by 10^d is a unit mod m. So the exact joint support for all fixed wheels is the product of the 2/5-primary suffix bank with the full coprime wheel, not an assumed independence of mixed local phases. This makes it precise why a finite prime wheel cannot exclude an entire unknown 6/7-tail language.

## Next proof obligation

A productive route is an explicit separation bound for pi on denominators 10^v-10^u, stronger than a generic irrationality measure (whose q^-mu scale is exponential in v). A second route is to use genuinely pi-specific special-function identities to link decimal and binary/odd-prime addresses, not just prove that arbitrary restricted words mix. The beta threshold above quantifies what such a theorem would need. The two supplied manuscripts clarify why their current approximation scales are insufficient for this exact digit problem. No assertion of a proof of infinitely many non-6/7 digits is made.

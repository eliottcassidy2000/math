# A power-size physical factor bank still misses prime corridors

This upgrades the [fixed-radius CRT obstruction](https://github.com/eliottcassidy2000/math/blob/3a9ae16617a50e873bdd3b6057bb8bad22abc7ad/research/heraclitus_gilbreath_fixed_physical_factor_bank_density_20261214.md). Let A be a fixed nonempty set of positive half-gap addresses, k=|A|, and assume {0} ∪ 2A is admissible. There is a constant δ>0 depending on A such that, for every sufficiently large X, at least c_A X/(log X)^(k+1) prime launches P in (X,2X] have both properties:

* The next prime exceeds P+2 floor(sqrt(log X)).
* Every named label P+2a, a in A, is composite and has no prime factor at most X^δ.

Hence none of the named labels shares a factor with any other odd label at half-distance at most X^δ. They also avoid every prime divisor of any fixed finite cache, for X sufficiently large. The exponent applies to physical radius, not to the number of neighboring prime launches. No claim is made about an actual fold-selected hot mask.

## Sieve input

Use the [combinatorial fundamental lemma](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/#:~:text=Lemma%2017) with bounded coefficients, level D=X^(1/3), and sifting range up to z=X^η, where η is a sufficiently small constant depending only on k and fixed local factors. An upper-bound application gives at most a constant times the local Euler product times the mass, plus the sum of absolute remainders for squarefree d≤D. The lower bound is at least half the predicted mass minus the same error when D is a sufficiently large power of the sifting range. The required interval product bound follows here from the uniform local bound g(ℓ)≤r/ℓ+O_r(ℓ^−2) for all large ℓ and Mertens; small primes contribute bounded constants. Allowing the forbidden residues to depend on ℓ does not change the lemma. We use the prime number theorem and the [Bombieri–Vinogradov average progression estimate in its weighted form](https://www.degruyterbrill.com/document/doi/10.1515/forum-2025-0172/html), Lemma 2.10 there.

## 1. Lower bound among prime launches

Put y=X^δ, with δ<η to be chosen independently of X. For primes P in (X,2X], sift the k forms P+2a at all primes ℓ≤y. With ν(ℓ) the number of distinct nonzero forbidden residues −2a mod ℓ, the local proportion removed is g(ℓ)=ν(ℓ)/(ℓ−1). The zero residue is excluded from the sampling space since P>y. Admissibility makes g(ℓ)<1 and ν(ℓ)=k for all sufficiently large ℓ. CRT gives at most k^ω(d) reduced classes for a squarefree modulus d; Bombieri–Vinogradov bounds the sum of their absolute remainders by O_{A,M}(X/log^M X) for any fixed M. For example, let Δ(d) be the maximum error in one reduced class for (X,2X]. Cauchy–Schwarz splits the sum into the unweighted average of Δ(d) and the average of k^(2ω(d))Δ(d). The latter is O_A(X log^C X) from Δ(d)≪X/φ(d) and an Euler product. Thus the weighted error still saves arbitrary logarithmic powers.

The local product is asymptotic to a positive A-dependent constant times (log y)^−k. Taking δ below the lower-sieve threshold leaves at least c_A δ^−k X/log^(k+1) X launches. The positive c_A can be chosen independently of every sufficiently small fixed δ.

## 2. Remove prime labels at the named addresses

Fix j in A. If P+2j is prime, use the upper sieve on **integers** P in (X,2X]: sieve all k+1 distinct forms P and P+2a for ℓ≤y, but continue sifting just P and P+2j for y<ℓ≤z. Actual primes in these two coordinates are larger than z, so every unwanted launch survives. Above a fixed threshold the local root counts in these two ranges are k+1 and 2. The upper product is therefore

`O_A((log y)^−(k+1) (log y/log z)^2)`.

Errors are O_k(D log^{C_k} X): residue counting in an integer interval loses at most the number of allowed congruence classes in the count of the forbidden event, here at most (k+1)^ω(d) classes for d. Consequently this unwanted set costs O_{A,η}(δ^{−(k−1)} X/log^(k+1) X). Sum over j in A, then choose δ small enough that this total costs less than a quarter of the lower bound from Step 1. This extra sifting phase is essential: merely sifting all the coordinates to the same cutoff would not save a power of δ.

## 3. Remove prime labels elsewhere up to the corridor limit

Let B=floor(sqrt(log X)), so B≥max A eventually. For j≤B outside A, use the upper sieve on the k+2 distinct forms P, P+2j and P+2a for a in A. Sift only at primes 2B<ℓ≤y. Every surviving launch of the unwanted type obeys these tests, and the k+2 roots are distinct for all such ℓ, uniformly in j. The upper product is O_A((log(2B+3)/log y)^(k+2)), with the same uniform polynomially smaller error as in Step 2. Summing over all B choices gives o_A(X/log^(k+1) X) for fixed δ. In fact this part also works for B=o(log X/(log log X)^(k+2)) with B≥max A.

The remaining launches meet both requirements. Finally, a prime factor shared by two odd labels divides their nonzero half-difference. This proves the asserted physical-radius obstruction even if the factor bank sees every odd label in its radius.

## 4. Logarithmic isolation on both sides

In fact, replace sqrt(log X) above by floor(c log X) for some c>0 depending on A, and require **no other prime on either side** within twice this distance. Keep the same power-size roughness. To see this, do not drop every prime up to 2B in Step 3. Instead start sifting at a sufficiently large fixed prime threshold depending on A and k. For an integer j with 0<|j|≤B outside A, define F(j)=∏_{a∈{0}∪A}(j−a), a nonzero integer. With r=k+2, the local roots are all distinct except at primes dividing F(j) or the fixed differences between the offsets in {0}∪A. The ratio of a collision factor to a full r-root factor is at most 1+C_r/ℓ above the fixed threshold. Therefore the upper sieve yields, with a constant uniform in j,

`O_A(X(log y)^−r ∏_{ℓ | F(j)}(1+C_r/ℓ) + D log^{C_r'} X)`.

The average collision product over these j is bounded. Indeed, write G(m)=∏_{ℓ | m}(1+C_r/ℓ) for m nonzero, and bound the product by ∏_{a∈{0}∪A}G(j−a). Hölder reduces this to bounding ∑_{0<|m|≤B+max A} G(m)^(k+1) by O_A(B). Each local factor of that power is at most 1+C'_r/ℓ, so expanding into squarefree divisors and summing multiples bounds the mean by a constant times ∑_{d squarefree}(C'_r)^ω(d)/d², which converges. Thus the total number of unwanted other prime neighbors is O_A(B δ^−r X/log^r X) plus a negligible error. After choosing δ using Step 2, choose c small enough to spend less than another quarter of the lower bound. The argument works for negative j with no change to the weights, since all labels in question are positive and exceed z.

A fixed reduced starting phase P≡b mod W can also be prescribed provided b+2a is coprime to W for each a in A and the pattern is admissible at primes not dividing W. In Step 1 use progression b mod W and sieve only primes not dividing W. The residue count uses moduli Wd (still below the Bombieri–Vinogradov level for large X), and the lower main constant changes. Unrestricted upper bounds in Steps 2–4 remain valid. This allows finite wheel-based mask selection on each allowed phase and an entirely blank short prime tape, not selection by a long fold.

## Scope

The construction is unconditional and holds in every sufficiently large dyadic interval. It does not identify the addresses selected by the actual absolute-difference fold, establish a Cramér-scale maximum gap, or decide Gilbreath. It isolates the missing step sharply: any proof using a bounded (or sufficiently small power-size) physical shared-factor search has to use a structural property distinguishing fold-selected hotspots from arbitrary fixed admissible masks.

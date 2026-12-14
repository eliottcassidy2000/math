# Growing-depth and growing-run sieving for the actual prime difference wall

**Status:** unconditional upper bound for the number of starts, not a maximum-run bound. Extends [Weil's single-entry sieve](https://github.com/eliottcassidy2000/math/blob/283effad212caf607bceb704153684786978caa8/research/weil_gilbreath_fixed_depth_uniform_large_modulus_divisibility_sieve_20261214.md) and [Shannon's fixed-depth joint sieve](https://github.com/eliottcassidy2000/math/blob/89125c95949668af60084c870aca7a1992f313dc/research/gilbreath_actual_prime_fixed_depth_joint_divisibility_sieve_20261214.md) by making the dimension loss explicit. Fixed-depth periodic or low-dimensional output families also fit the same proof.

## Statement

Use natural logs. Let J=log log X, X≤x≤2X, X^ε≤H≤X with fixed ε>0. Start with the half-gaps of consecutive primes, and apply Dg_i=|g_{i+1}−g_i| d times. Count starts of r consecutive depth-d outputs for which all k=d+r+1 supporting primes lie in (x,x+H]. Assume d,r≥1 and k≤J. Specify r₀ literal zeros and r₁=r−r₀ positive divisibility tests with moduli m_j≥2, allowing different moduli. For any 1≤L≤log X, the number of starts is

    ≪_ε (H/log X) [
       k/L + exp(C_ε k log(2J) + (log 2)dr)
               × L^(d+r₁) / ((log X)^r₀ ∏ m_j)
    ].

All dependence on d,r and the moduli is visible. An empty product is 1. More generally, for any family F_B of allowed output vectors in {0,…,B}^r, B=ceil(L log X), replace the second term by

    exp(C_ε k log(2J) + (log 2)dr) × L^d |F_B| / (log X)^r.

The same bound for a single exact vector works whether or not the vector arose from a periodicity claim; an unknown P-periodic shape has |F_B|≤(B+1)^P.

## Step 1: charge large gaps, then invert from the newest endpoint

The sum of all half-gaps between primes of the interval is at most H/2. Every half-gap greater than B touches at most k counted windows, so discarding all such windows costs O(kH/B).

For the surviving windows write g_i=u+v_i, with v_0=0, |v_i|≤B and 1≤u≤B. First differences, and hence all outputs, depend only on v. Choose the first d−1 nontrivial v coordinates freely. For each next coordinate, fix its left context. The corresponding output, as a function of this newest coordinate, is a composition of d maps of the form t↦|t−a| with constants fixed by the context. Indeed the rightmost entry changes at each step by subtracting the adjacent entry to the left, whose cone does not touch the newest input. Every exact target has at most 2^d preimages. Prescribing a full vector costs at most 2^(dr) choices for the r new coordinates, in spite of overlap. Thus there are at most B(2B+1)^(d−1)·2^(dr)·|F_B| gap tuples. Literal zeros allow only one height. A positive multiple of m_j allows at most floor(B/m_j) heights; all physical outputs are at most B. The translation trick applies to real inputs, so it remains valid even if some v coordinates are negative.

## Step 2: a dimension-uniform Selberg bound for each gap tuple

The prime offsets 0=h_0<…<h_(k−1)≤2kB are distinct. Put Δ=∏_(i<j)(h_j−h_i), so log Δ=O(k²J). Sift only at primes 2k<p≤z with p∤Δ, with R=H^(1/4) and z=R^(1/(C₀k)) for a large absolute C₀. Each good prime excludes exactly k residue classes, and the actual primes all exceed z.

In [Selberg's upper-bound sieve](https://www.mathunion.org/fileadmin/ICM/Proceedings/ICM1950.1/ICM1950.1.ocr.pdf#page=294), the denominator G(R) is the sum over squarefree good-prime s≤R of ∏_(p|s)k/(p−k). Replacing k/(p−k) by k/p, the untruncated sum is T=∏_good(1+k/p). Its normalized squarefree product measure has E(log s)≤k∑_(p≤z)log p/p≪k log z≤(log R)/2 for C₀ large. Markov gives G(R)≥T/2. The log of the product with no Δ exclusions is ≥k(log log z−log log(2k))−O(k) by the reciprocal-prime estimate and ∑_(p>2k) k²/p²=O(k). Omitting p|Δ costs at most k∑_(p|Δ,p>2k)1/p. Split at Ck²J: the high-prime part is O(k), since the total log of distinct factors is at most log Δ; the low-prime part is O(k log(2J)) even bounding by harmonic sums over all integers. Since log z≫_ε (log X)/k,

    G(R) ≥ (log X)^k exp(−C_ε k log(2J)).

For clarity, the square-weight error is uniform too. The optimized coefficients are bounded by 1 in absolute value: their magnitude at squarefree d is G_d(R/d)·∏_(p|d)(1−k/p)^(−1)/G(R), where G_d omits primes of d. Multiplying each summand in G_d(R/d) by every divisor of d gives disjoint contributions to G(R) with total exactly that numerator. For lcm s, the number of ordered coefficient pairs is at most 3^ω(s); the CRT interval remainder has magnitude at most k^ω(s). Hence the error per tuple is bounded by

    Σ_(s≤R²) τ_(3k)(s) ≤ R²(1+log R²)^(3k−1).

Even multiplying by every potential tuple (B+1)^(k−1), the error is H^(1/2)exp(O(kJ))=H^(1/2+o(1)). For H≥X^ε this is smaller than the discarded-window term. Multiply the per-tuple main term H/G(R) by the count in Step 1 and use k=d+r+1.

## Consequences and what they do not say

Fix 0<η≤1. If each test is a literal zero or is positive divisibility by m_j≥(log X)^η, choose L=exp(ηrJ/(4k)). The moduli and the zeros together give a denominator ≥exp(ηrJ), while L^(d+r₁)≤exp(ηrJ/4).

* For r≥1 and k≤c_ε ηJ/log(2J), the second term decays to zero and k/L=o(1), with c_ε small enough. This gives density-zero starts even for a single zero at a depth growing like a small multiple of log log X/log log log X.
* If r≥log(2J), k≤c_ε ηJ already suffices, with c_ε small enough. The sieve loss and the inversion loss are each bounded by a small multiple of ηrJ, and k/L=o(1). In particular d and r can both be of order log log X.

Density here is normalized by H/log X; no lower bound for primes in all allowed intervals is asserted. Nothing here controls the longest run, gives the Cramér-scale gap cap, or handles divisibility by a fixed small odd prime or long parity runs. Those tests do not remove enough allowable heights to pay for the generic tuple sieve. A different argument must preserve the wheel information instead of throwing away every bad prime.

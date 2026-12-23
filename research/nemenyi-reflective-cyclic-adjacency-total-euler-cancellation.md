# Exact cancellation: cyclic reflective adjacency and cyclic shadow have the same total count

Standalone pure mathematics pass 000087 (manifest quantum-key PKE; source methods excluded). This is a new consequence of the full cyclicity census, not a claim derived from numerology.

For an even fixed-converse tournament on 2k vertices let K be its symmetric shadow. Write c_k=∏_{i≤floor((k−1)/2)}(1−4^−i) and C_k the previous fixed-converse spectral fiber count. Then
  Pr(A is cyclic)=Pr(K is cyclic)=c_k[1−2^(1−k)·1_(k≡0 mod4)]
EXACTLY, at every k≥1. The two events are not equal: repeated primary factors can destroy cyclicity in a cyclic shadow or rescue cyclicity in a noncyclic shadow. Their total masses cancel precisely. Thus ≈0.688 of large reflective even tournaments are cyclic adjacencies, not just the ≥0.344 bound from squarefree shadows. The same limiting proportion holds under uniform unlabelled self-converse sampling by asymptotic rigidity.

More precisely if a compatible shadow polynomial f=∏P^e is prescribed, the count of labeled fixed-R tournaments with that f and cyclic full adjacency is
 C_k [ ∏_{P:e≥2}(1−χ(P)/2^deg P) − 1_(f square)2^(−k/2) ],
where χ(P)=(-1)^(trace coefficient of P). Since the full adjacency square-root characteristic polynomial bijects with f, this is also the exact cyclic-adjacency spectrum census. It distinguishes the two Artin–Schreier signs quantitatively.

## Proof: sum over local Jordan partitions
The full primary-form cyclicity formula gives local mass T_P/G_P. Put q=2^deg P, let e denote total primary multiplicity. At e=0 or1 this mass is one. At e≥2:
* The one-block partition has mass equal to its earlier safety weight w_P, because N_S/G=1 for one cyclic block.
* A two-block partition can be safe only at P≠z and only for lengths (e−1,1). If e>2, differing lengths give T_P/G=q^(−1) directly from the off-diagonal block products; the length-one form is automatically nonalternating. If e=2, the partition (1,1) is safe exactly for a nonalternating nonsingular symmetric 2×2 leading form, giving |GL(2,q)|/[O_dot(2,q)|GL(2,q)|]=1/q. No other partition contributes.
For nonzero P with trace one, the sum is 1+1/q; with trace zero, 1−2/q+1/q=1−1/q. For P=z, only one block can be safe and its weight is1/2, which also equals 1−χ(P)/q. Thus the summed local mass is the universal expression 1−χ(P)/q whenever e≥2. The global alternating subtraction is exactly the prior cyclic-shadow subtraction: safe globally alternating forms can arise only with every primary partition one block, f square, giving fraction 2^(-k/2). Multiplying by |O_dot(k,2)| and the uniform tournament preimage count proves the refined formula.

## Euler-product cancellation
Use a formal variable u and multiplicative trace character χ on monic polynomials. Since nonzero-degree monic polynomials split evenly between the two trace coefficients,
 Σ_{f monic} χ(f)u^deg f=1,
while the unweighted sum is 1/(1−2u). For the safe local masses before alternating subtraction, the generating function is
 ∏_P [1+u^d+(1−χ(P)/2^d)u^(2d)/(1−u^d)]
 = ∏_P (1−χ(P)(u²/2)^d)/(1−u^d)
 = 1/(1−2u).
Indeed the numerator product is the inverse of the signed all-monic generating function evaluated at u²/2, hence identically one. The generating function with additional weight χ(f) is likewise one: the numerator unchanged, denominators now 1−χ(P)u^d. These exact power-series identities show the total safe mass is 2^(k−1) per trace bit for k≥1. 

When k even, square polynomials have trace zero and number 2^(k/2); multiplying their common alternating subtraction 2^(−k/2) removes exactly one stratum-weight at trace zero. Since the actual tournament trace is binom(k,2) mod2, this correction applies iff k≡0 mod4. Dividing by 2^(k²) and using C_k=2^(k(k−1)+1)c_k yields the theorem.

## Check and arithmetic meaning
The previously exhaustive all-shadow tests at k≤4 now take a simpler form: sums of safe shadow counts 1,4,24,336 match exactly the cyclic-shadow totals, even though individual spectral counts differ (e.g. k4, f=(z+1)^4 gives36 cyclic shadows but60 cyclic full adjacencies from all Jordan types; f=z⁴ gives36 versus12). These are literal offsetting signed irreducible factors, not coincidental equality of small samples. The exact generating-function cancellation explains why trace-one repeated factors rescue precisely the global mass lost to trace-zero factors.

Three archive roots: MRB's alternating prime Euler sums, the 4→5 arithmetic defect that can be repaired by changing the chart, and the odd-cycle/Fermat factorization clock. The two opposite spectral events cancel through a signed Euler factor, a concrete addition-to-multiplication dictionary. It is a complete cyclicity count in this fixed-converse ensemble, not a proof of Collatz or unrestricted A000568.

Preceding complete primary criterion https://github.com/eliottcassidy2000/math/commit/b5cd232ba1e3c51e275148f240d0b5bd4c81cb9e .

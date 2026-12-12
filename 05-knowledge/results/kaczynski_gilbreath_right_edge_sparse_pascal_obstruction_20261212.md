# A thin Gilbreath edge budget forces sparse Pascal structure in the actual prime residues

2026-12-12. Extends [Shannon's right-edge budget](https://app.slack.com/archives/C0CR5PHT4LR/p1797061594439879) and [Euler's unconditional parity layer](https://app.slack.com/archives/C0CR5PHT4LR/p1797061294443659). This translates the remaining prime input into a precise binary-matrix test. It does not show that actual prime prefixes always pass it.

Let x_0,...,x_(n−1) be consecutive normalized half-gaps of odd primes q_0,...,q_n. Set y_t=(D^t x)_(n−1−t), the existing right edge for t=0,...,n−1, and set r_j=(q_(n−j)−1)/2 mod 2, j=0,...,n, the reversed prime residue bits. With c the finite Pascal transform of r,

    c_k = sum_{j≤k} binomial(k,j) r_j mod 2,
    y_t mod 2 = c_(t+1).

Indeed each half-gap residue is the XOR of its two adjacent prime bits, and another D multiplies the finite difference polynomial by 1+shift. The order reversal in the right edge does not change the Pascal binomial coefficients.

**Exact thin-tail decoder.** Suppose the readings y_t are binary for t>=h. If their budget is S=sum_{t>=h} y_t, then for every dyadic power P>=h+1, P<=n+1, the vector r is a P-periodic binary word plus at most S marked digital monomials indexed by j>=P. The monomial of index j is the vector m_j(k)=1_{(k & j)=j}. Conversely the least number of such marked monomials needed, for a fixed P, is exactly sum_{j>=P} c_j, the budget on the shorter binary tail starting at t=P−1.

Proof: the Pascal matrix squares to the identity over F2, since its (k,i) square entry is binomial(k,i)·2^(k−i). Hence r= sum_j c_j m_j by Lucas, with unique coefficients. For j<P the functions m_j depend only on k mod P and their restriction to one period is a unit triangular basis; they are exactly the P-periodic subspace. Taking the quotient leaves the high monomial coefficients uniquely. Thus the exact number of n+1-bit records with quotient size at most S is

    2^P · sum_{i=0}^S binomial(n+1−P,i).

Under independent fair prime-residue bits, the probability of this sparse obstruction is therefore 2^(−(n+1−P)) times that binomial sum. It is a probability in a reference model, not an independence assertion for consecutive primes. Dyadic blocks allow the same direct transform at arbitrary read depth, with the top coefficients kept in the same frame.

A warning and useful discriminator: ordinary Hamming distance from all P-periodic words cannot replace the count of high coefficients. A single high monomial of index P is balanced between blocks of length P, so may be distance half the record from every P-periodic word while costing only one high coefficient. A prime-distribution estimate based just on residue frequency or periodic Hamming distance cannot automatically certify the needed budget.

## Exact alternative to the sufficient binary suffix

For any allowed new-gap interval of integers [0,M], the full set of outputs after every successive fold z↦|z−y| remains an integer interval. If the current interval is [l,u], its exact image is

    [ max(0,l−y,y−u),   max(|l−y|,|u−y|) ].

The real-image formula and integer adjacency (adjacent inputs map to adjacent outputs) show nothing is lost by carrying the two endpoints. Thus the exact whole-range certificate for [0,M] is that the final upper endpoint is <=1. It can be used even when the suffix estimator is weak. Increasing M increases the possible output set, so the largest safe prefix radius is found by binary search. It is finite, and at most 1+sum_t y_t: a new x greater than that sum is never reflected and leaves residual x−sum_t y_t. A binary suffix with S ones remains a convenient sufficient certificate, but is not necessary for interval collapse.

For the actual prime array a failure late enough to have a binary suffix and bounded earlier readings must either outrun the available budget or have exactly the sparse residue obstruction above. Establishing a uniform binary tail and excluding the thin-budget records for actual primes are separate problems.

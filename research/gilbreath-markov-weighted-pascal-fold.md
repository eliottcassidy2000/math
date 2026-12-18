# Markov-weighted Pascal cooling near a dyadic fold

The [independent-site recursion](https://github.com/eliottcassidy2000/math/blob/0a1884d1a7c87e0fe30255544552907e2e0ab88b/research/gilbreath-fixed-parity-biased-handoff-linear-pascal-recursion.md) evaluates an extreme-valued even run by weighting a binary Pascal code. Here nearest-neighbor dependence is allowed; no factorization into site marginals is needed.

Let the run have length L, let 1 ≤ D < L, and take a power of two P ≥ D. Write r=P−D. Assign nonnegative weights
`a_0(x_0) ∏_{i=0}^{L−2} B_i(x_i,x_(i+1))`.
This includes an inhomogeneous binary Markov law. The formulas also allow deterministic or zero transitions.

1. Every cooling word has a unique P-periodic extension: Δ^D=0 determines the infinite extension from its first D entries, and Δ^P=0 implies period P. Conversely the extension cools iff its first period does. Fold the bonds into their residues j modulo P by entrywise multiplication of their 2×2 matrices, obtaining K_j. Unused factors are ones. Keep the initial factor a_0 at residue zero. This folding costs O(L+P).
2. Each cyclic window of length D+1 in the period gives one linear check. It suffices to keep the first r check starts. Indeed y=Δ^D x satisfies Δ^r y=Δ^P x=0, so its first r values determine it. When r=0 there are no checks. Write c_j in F_2^r for the contributions of site j to these checks.
3. Fix the bit at residue zero. Traverse the period in order, carrying only the last bit and the accumulated syndrome. Choosing b at site j uses bond K_(j−1) and XORs b c_j into the syndrome. At the end close with K_(P−1), and take only syndrome zero. Sum the two anchored runs. If the weights are unnormalized, divide the net weight by the unconstrained path weight.

This evaluates exact cooling in O(L+P·2^r) arithmetic operations and O(P+2^r) storage if the masks fit in a word (or count r-bit operations separately). Site-mask construction costs at most O(P·r), absorbed by the stated time bound. Thus at D=P−r with r fixed the dependence costs only a constant factor. At the dyadic depth D=P it is a trace of a product of 2×2 matrices (absorb a_0 in K_0); one fold earlier it is the even-parity sector of the same trace. There is no need to pad a run to a full physical period: the missing bits have neutral weights and are uniquely determined by the first D bits on admissible words.

For comparison, with a stationary homogeneous transition matrix `[[u,1−u],[1−u,u]]` and a fair initial bit, length six at depth four has success probability `[1+(2u−1)^4+2(2u−1)^2]/4`: the two equalities x_0=x_4 and x_1=x_5 are parity checks on four consecutive increments each, and their XOR checks two increments. All six site marginals are fair, yet this differs from 1/4 unless u=1/2. Hence matching every individual site marginal is insufficient even at a power-of-two fold.

This is a synthetic dependent-height benchmark on a fixed parity tape. With independent Markov runs separated by the fixed odd sites, multiply the run probabilities. Neither the Markov hypothesis nor a bound for genuine prime gaps follows.

Exact integer replay against enumeration on all 66 pairs (L,D) with 2 ≤ L ≤ 12 and 1 ≤ D < L agreed, using inhomogeneous bond weights including zeros.

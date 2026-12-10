# Endpoint-blind TV compression of the phase split needs at most six reports, and six is sharp

December 10, 2026. [The parity correction](collatz_lift_swap_parity_failure_and_exact_compression_gap_20261210.md) shows that one bit preserves total variation if it is allowed to read the endpoint before encoding: report the sign of the coefficient of the endpoint's defect word. What if one must encode the split without peeking at the endpoint, but the decoder still sees the endpoint? The exact minimum number of messages is
    budget b:      2   3   4   5   6   7   …
    minimum:       2   4   4   5   6   6   …
for 2≤b<a. The answer is unchanged if the encoder may randomize. This is different from [compressing both the endpoint and the split](harmonic_collatz_phase_global_alphabet_information_law_20261210.md).

## Conflict graph

Use the [one-swap two-letter expression](harmonic_collatz_phase_swap_all_budgets_20261210.md). A degree-b word on A,B labels one endpoint residue mod 3^b. For every pair of distinct surviving starts these signed defects and their two translates occupy disjoint coordinates. So grouping red counts r,s preserves TV exactly if they never have opposite nonzero coefficients at the same word. Make r,s adjacent if an opposite sign occurs. The minimum alphabet is the chromatic number of this graph: each report must contain only an independent set, and proper coloring suffices. For a randomized encoder any report receiving positive weight from two conflicting vertices still causes strict cancellation. Choosing one possible report per vertex yields a deterministic proper coloring, so randomization cannot improve the minimum.

## The word sign rules

Let δ=w−z and suppress an overall sign for each word. The possible words and their coefficient polynomials have the following forms:
* Two B runs, A^ε B^i A^j B^k A^h, with ε=0 or 1 and i,j,k≥1: a monomial times δ³. Its nonzero coefficients alternate with red degree.
* U_i = B^i A^h, i,h≥1 and i+h=b: δ z^(i−1)(w^h−z^h).
* AB^i, i≥1: δ² w^(i−1).
* V_i = AB^i A^h, i,h≥1 and i+h+1=b:
      δ z^i (w^h−z^h) + δ² w^(i+h−1).

To derive the list, the difference is (1+zA)(R S R^(-1)−S)(1+wA)^(-1), where R=(1+wB)/(1+zB), S=(1+wA)/(1+zA). The constant term of S cancels inside the parentheses. Choose positive runs from both sides of S for the first form. Choose a positive run only on the left for U and the first summand of V; the trailing A powers sum geometrically using δ. If there is a run only on the right, the identity
    (1+zA) · sum_{j≥1} (−z)^(j−1) A^j = A
forces the initial A run to have length one, giving AB^i and the second summand of V. With no B run everything cancels.

Two consequences hold for b≥4. First, within the interior red counts 3,…,b−2, there is no edge joining equal parities: a two-B word alternates, U's only interior support is an adjacent low pair, V's only interior support is likewise an adjacent pair, and AB^i has no interior support. Second, 0 and 2 never conflict. For two B runs this follows from alternation; for U these degrees cannot both occur; for AB^i the signs agree. For V, if i=1 use the simplified polynomial δ(w^(h+1)−z^(h+1)), which has no degree-two red coefficient when b≥4. If i=2 its first summand adds a degree-two term of the same sign as δ²; for i≥3 it adds neither degree. Thus color 0 and 2 together, leave 1,b−1,b separate, and color the interior by parity. This uses 4,5,6 colors respectively at b=4, b=5, b≥6.

## Lower bound witnesses

For b≥4, b−1 and b are adjacent by U_1. Each is adjacent to every r in 1,…,b−2: use U_(r+1) for the comparison with b−1 and U_r for the comparison with b. Even when a low and high term coincide at r=b−2 in U_(r+1), the combined coefficient has the required sign, since that polynomial is then a monomial times δ². The first min(4,b−2) positive red counts form a clique: adjacent r,r+1 are witnessed by U_(r+1), the pair (1,3) by V_3, the pair (1,4) by V_4, and (2,4) by V_3, whenever present. Adjoining the two high vertices proves the lower bounds 4,5,6. At b=3, BAA has coefficient vector up to sign (−1,1,1,−1), BBA witnesses (1,2), and BAB witnesses (0,3), so the graph is K4. At b=2, BA and AB have opposite coefficients proportional to (w−z)², giving a two-color path.

Thus parity can be wrong without forcing a growing alphabet: four boundary symbols plus the two parity symbols for the remaining counts suffice at any large budget. These are TV statements for the symbolic residue channel, not claims that the coarse messages preserve full likelihoods.

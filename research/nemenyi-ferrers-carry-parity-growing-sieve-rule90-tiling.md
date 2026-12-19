# Carry parity doubles the usable depth of the Ferrers growing sieve

The [carry-chamber sieve](https://github.com/eliottcassidy2000/math/blob/41687579f318080982e4c11b93888a40460c3c00/research/zeckendorf-dyadic-sandwich-growing-wheel-chamber-sieve.md) resolves each integer carry chamber down to size comparable to 4^(-K). The actual binary carrier used by Rule 90, Gilbreath parity, and a named tournament cube is coarser. Its word measure is *exactly* 2^(-K), and each fiber is a union of only O(K) intervals. Consequently the six-form sieve works for every binary word up to K≤(1−δ)log₂X, rather than the half-logarithmic scale required to resolve the shortest integer chambers. This is a proved statement about almost-prime sandwich seeds and synthetic binary inputs, not about consecutive primes.

## Exact phase geometry

Use the [original carry convention](https://github.com/eliottcassidy2000/math/blob/475455b3d2faee3f338c6465958ecf840a8f8b4a/research/hadamard-ferrers-dyadic-sandwich-carry-staircase.md): α=(√5−1)/2, B(u)=floor(α(u+1)), E=B(u)−αu, and d_j=floor(α−2^j E) for j=1,…,K. Set y={−E} on the circle and T(y)=2y mod 1. Then
    d_j mod 2 = 1 exactly when T^(j−1)y ∈ [(1−α)/2, 1−α/2).
The two cells are semicircles, and T restricted to either cell sends normalized length to full circle length, bijectively off endpoints. Backward composition of these full branches gives every specified word mass exactly 2^(-K). Each inverse branch is injective, piecewise affine on the circle, with just one discontinuity. Composing K such branches adds at most one discontinuity per stage, since the input to the new branch is an injective function of the terminal phase. Its image in the original E interval therefore occupies at most K+2 subintervals. Endpoints have measure zero and the irrational positive seed phase meets none of the observed cuts. The abstraction here is a finite union of marked integer chambers, not the least-width one. For example at K=3 the fifteen integer chambers give only eight binary words, each of total length 1/8.

## Sieve proof at the longer scale

As in the archived growth theorem keep 2u±1,4u±1,8u±1 as the six screening forms for X/2<u≤X. Fix 0<δ<1 and K≤(1−δ)log₂X. For any parity word w, any progression u≡r mod d has
    X·2^(-K)/(2d) + O((K+2)d log(2X))
occurrences in the word fiber, by applying the archived uniform interval discrepancy bound separately on its at most K+2 pieces. Write ρ(d) for the number of forbidden congruence classes on a squarefree d, and V(z) for the product of (1−ρ(p)/p) over p≤z. Replacing the single-interval discrepancy by this finite union multiplies the archived sieve remainder by only O(K). Summing absolute remainders through D=X^(δ/4) gives O(K D² log^6(2X)), from ρ(d)≤6^ω(d), while X2^(-K)≥X^δ. The dimension-six fundamental lemma in the archived argument therefore gives, at z=exp(sqrt(log X)), uniformly for all words,
    (1+o(1)) (X/2) 2^(-K) V(z).
A sufficiently small fixed β=β(δ)>0 also gives a lower bound comparable to that main term for z=X^β. Every word is realized on simultaneous almost-prime flanks with a bounded count of prime factors. Neither result claims any of those flanks are simultaneously prime.

## Literal binary transfers

* Put the K carry bits on row zero of an adjacent-XOR triangle. Its first K left-edge bits are P_t=∑_{i=0}^t binom(t,i)b_i mod 2. This Pascal map is unit triangular, so every prescribed left-edge trace has exactly one source word and obeys the same screened count. Via the coordinate 2i+t this is the [archived Rule 90 realization of Gilbreath parity](https://github.com/eliottcassidy2000/math/blob/7e9504dffc817b749d905856257317df9565d737/research/rule30-quiescent-permutive-family-and-gilbreath-source-cone.md).
* Put the same word on any K named free chord slots of a [fixed-spine tournament cube](https://github.com/eliottcassidy2000/math/blob/7e9504dffc817b749d905856257317df9565d737/05-knowledge/results/tournament_cube_zeckendorf_ferrers_packing_20261209.md), keeping other arcs fixed. Every resulting labeled tiling also obeys that same screened count. An unlabeled projection can merge words and does not retain this per-label statement.

This comparison explains where the factor 4 enters and where it disappears. It comes from resolving nearby **integer carry cuts**, not from the binary update. The argument does not show that fourth-power information is universally sufficient. It also does not transfer the synthetic starting words to actual consecutive prime gaps, or control the signs and magnitudes of their integer differences.

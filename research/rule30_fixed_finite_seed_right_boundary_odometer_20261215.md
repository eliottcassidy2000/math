# The expanding Rule 30 boundary is a dyadic odometer for every finite nonempty seed

This concerns a fixed seed, including the single live cell, and a strip moving with its right edge. It is not a center-column theorem and does not sample random initial data. It refines the [nested odd-tournament encoding](https://github.com/eliottcassidy2000/math/blob/dfb668282511ae24aef495850f7f0e2a55044b8e/05-knowledge/results/shannon_rule30_nested_odd_tournament_shells_20261211.md): a small prescribed set of actual cross edges, rather than the whole row, reads the time phase.

Write \(a_t(x)\) for the cells. A finite nonempty seed initially supported between its left and right live sites \(\ell,r\) has extremes \(\ell-t,r+t\) at time \(t\): both outward single-live inputs endure. Set \(L=r-\ell\), and \(u_t(k)=a_t(r+t-k)\) for \(k\ge0\), with \(u_t(k)=0\) for \(k<0\).

## Exact period budget

The moving-frame update is
\[
 u_{t+1}(k)=u_t(k)\oplus(u_t(k-1)\vee u_t(k-2)).
\]
Each finite prefix \(u(0),\ldots,u(K)\) evolves by a triangular permutation. Write \(P_K\) for its orbit period. When one coordinate is appended, its update over one prefix cycle is either unchanged or flipped. Thus \(P_0=1\) and each step preserves or doubles the period. Moreover
\[
                 P_K>(K-L)/2.
\]
Indeed if \(K\ge L+2P_K\), the cell at depth \(L+2P_K\) is initially zero and is the leftmost live cell at the return time \(P_K\), a contradiction. Hence there is a first depth \(k_j\) at which the period reaches \(2^j\) for every \(j\ge1\), with \(k_j\le L+2^j\).

At that depth the previous prefix has period \(2^{j-1}\), and its carry flips the new coordinate. Hence \(u_{t+2^{j-1}}(k_j)=1-u_t(k_j)\) for every \(t\). The first \(j\) marked cell values recover \(t\bmod 2^j\) recursively: given the lower \(j-1\) bits, one value at \(k_j\) distinguishes the two possible lifts. Precisely \(j\) binary reads are necessary by counting and sufficient by this construction. The marked depths depend on the seed, but not on the sampled time. A finite certified replay for the single seed starts with depths \(1,3,4,6,7,9,15,16,24,25,27,29\), where depth zero is the rightmost cell. The recurrence, not this list, proves the result.

The product-topology closure of the moving-frame orbit is therefore conjugate to the adding machine on \(\mathbb Z_2\). Continuity and bijectivity are explicit: expanding \(t\) as a 2-adic phase determines every finite prefix from its finite period; the marked cells invert the phase; the ordinary nonnegative times are dense on every finite cycle. There is no assertion about the unshifted center \(a_t(0)=u_t(r+t)\), whose depth increases with time rather than staying fixed.

## Tournament read

For the single seed, in the existing two-rail encoding the right strip at depths \(1\le k<t\) is read from the edges \(A_k,B_t\). Consequently, once \(t>k_j\), the star of \(j\) cross edges \(A_{k_i},B_t\) recovers the row's phase mod \(2^j\), without inspecting the incident arcs to any other vertices or the left strip. Phase has been encoded in actual Rule 30 edge data, not attached as an artificial vertex label. This is not a claim about recovering a row from an arbitrary unmarked \(j+1\)-vertex subtournament.

Related but distinct: [fixed-time seed inversion along a transversal](https://github.com/eliottcassidy2000/math/blob/421703842cef1d075e0dd2b830d3ef6320f5d630/05-knowledge/results/shannon_rule30_characteristic_transversals_20261211.md) changes the seed while holding geometry; the [reverse zero-run tower](https://github.com/eliottcassidy2000/math/blob/c16b7ff90297530f44976228832b177e909701fa/research/rule30_backward_zero_run_inverse_clock_20261214.md) is spatial preimage transport and can have an odd factor of three; here the seed stays fixed and the moving-strip temporal clock is exactly dyadic.

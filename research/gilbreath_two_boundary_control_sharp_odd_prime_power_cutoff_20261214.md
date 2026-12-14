# Two controlled edges give the sharp linear cutoff for odd-prime fold residues

This improves the [quadratic edge-shear cutoff](https://github.com/eliottcassidy2000/math/blob/12bf10c8897ade6264483928fb14cd4b6ff6f931/research/gilbreath_deep_odd_prime_sign_free_apex_surjectivity.md) and the [long-window signed-strip construction](https://github.com/eliottcassidy2000/math/blob/346b4875df1edb7a52f0605f711c54e6fe5bdc2f/research/gilbreath_long_odd_prime_windows_exact_apex_residue_set_20261214.md). The move is to keep both boundary lanes, not repeatedly reset one lane.

Let \(r\) be the length of the increment vector \(d_i=x_{i+1}-x_i\), \(0\le i<r\), from \(r+1\) top residues. The apex is the \(r\)-th absolute difference. For an odd prime power \(m=p^a\), suppose at least one *interior* \(d_j\), \(1\le j\le r-2\), is a unit mod \(p\). Let \(j_-\) and \(j_+\) be the smallest and largest interior unit indices, and let \(e\) be the number of unit extreme increments among \(d_0,d_{r-1}\). Over positive integer lifts of the specified top residues, the apex takes at least
\[
 \min\{m,\ r+j_+-j_-+e\}
\]
distinct residues modulo \(m\). In particular \(r\ge m\) suffices for surjectivity, and is sharp as a uniform cutoff whenever \(m\ge5\). For a prime \(p\), this is the exact sharp improvement from \(O(p^2)\) to \(p\). These are arbitrary lifts, not a claim of prime realizability.

## An inner strip drives two independent controlled recurrences

Write the raw initial row as \(d\). Each next raw row is the difference of neighboring signed entries of the current one; after width one there is a final sign. All symbolic signs are realized in a strict chamber, even with prescribed top residues, by the backwards construction and scaling in [Weil's theorem](https://github.com/eliottcassidy2000/math/blob/c37dde5fc03ca5d1bc0a78bd39700a23f660dc4b/research/weil_gilbreath_odd_moduli_universal_square_colors_and_edge_markers_20261214.md).

Until the width reaches two, freeze the signs in the inner strip to make its mod-\(p\) nonzero support evolve by neighbor OR. One zero and one nonzero necessarily produce a nonzero; with two nonzeros choose their relative sign to avoid equality, proceeding from left to right. Only differences between inner entries feed the next inner strip. Consequently this freezes it without ever constraining the two boundary signs.

Let \(L_t,R_t\) be the raw extreme entries at time \(t\), \(0\le t\le r-2\). Their recurrences have the form
\[
 L_{t+1}=\alpha_tL_t+b_t,\qquad R_{t+1}=\gamma_tR_t+c_t,\qquad
 \alpha_t,\gamma_t\in\{\pm1\}
\]
for \(0\le t\le r-3\). Here \(b_t,c_t\) are the already frozen, signed inner entries adjacent to the extremes. By the OR evolution, \(b_t\) is a unit for \(j_- -1\le t\le r-3\), and \(c_t\) for \(r-2-j_+\le t\le r-3\). The two lists supply at least \((r-1-j_-)+j_+=r-1+j_+-j_-\) unit terms.

The final two-input fold lets us choose independent signs of \(L_{r-2}\) and \(R_{r-2}\) in the apex. Unroll either boundary recurrence: the coefficients of its initial entry and all its forcing terms are arbitrary independent signs. Indeed they are the successive suffix products of its controls, including the final sign; specifying the suffix products recovers the controls by consecutive ratios. The two strips have independent controls even if at width three their forcings come from the same inner entry. This is the point lost when reading only one boundary. There are therefore at least \(r-1+j_+-j_-+e\) independently signed unit summands. Fix signs of every other summand. Adding \(\{\pm b\}\) for a unit \(b\) increases the cardinality of a proper subset of \(\mathbb Z/m\) by at least one, since translation by \(2b\) generates this whole cyclic group. Iterating proves the bound.

## Sharpness and the actual-prime certificate

Take \(d_1=1\) and all other increments zero. In every symbolic chamber the apex coefficient is a sum of \(r-1\) terms \(\pm1\): these are the \(r-1\) paths from index one in the input increment row to the apex. Thus there are at most \(r\) distinct residues, and the two-strip bound proves there are exactly \(\min(m,r)\). At \(r=m-1\) one residue is missing. If there is no interior nonzero at all, only the two disjoint outer paths remain and the exact set is \(\{\pm d_0\pm d_{r-1}\}\). If all increments have common \(p\)-adic valuation \(b<a\), apply the unit statement to the divided vector mod \(p^{a-b}\) whenever an interior unit survives; this tells which multiples of \(p^b\) actually occur.

For genuine consecutive-prime windows strictly above \(p\), and for the half-gap row at depth \(r\ge p\), the [exact count by maximal monochromatic prime runs](https://github.com/eliottcassidy2000/math/blob/9b45f3e8a487aec3f236759e5be7dce0c4d12ba7/research/gilbreath_universal_odd_prime_apex_exact_marker_count.md) therefore already applies: any nonzero interior increment of the half-gaps destroys sign-free nonzero certification. If all interior increments vanish, the \(r\) core primes walk by one fixed residue step. A nonzero step would meet zero by \(r\ge p\), so those primes form a monochromatic core. The endpoint test is exactly the one-exit or two-unequal-sign-orbit test from that count. At \(p=3\) the existing cutoff already equals three; no new maximum-gap statement for those certificates is obtained. This narrows what residue-only certificates can prove and still leaves the actual growing mod-three plateau open.

The [disjoint triangle / odd-phase atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-disjoint-triangles-odd-phase-colors.md) suggests keeping the boundary owner separately from the overlap; here the two outer controls are disjoint even when the same frozen inner value drives both. For a general odd composite, avoiding equality in each prime factor with one common sign can fail; this proof does not assert a CRT classification over several primes.

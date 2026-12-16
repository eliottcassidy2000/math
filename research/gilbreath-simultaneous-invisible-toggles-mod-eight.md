# Simultaneous invisible Gilbreath sign edits and the full interior quotient

Start from [Euler's isolated mod-eight ledger](https://github.com/eliottcassidy2000/math/blob/e805a640ec57152058600bbad57676306cc64388/research/gilbreath-mod-eight-inactive-gates-hamming-slices.md). The isolated caveat can be removed for edits at gates that are all invisible at the preceding precision, even in a signed reference. The all-positive slice invariant, however, is not a signed-reference invariant.

## Simultaneous invisibility theorem

Take the directed triangular two-parent transport with arbitrary fixed signs. Index a gate by (u,i), u steps above the source row, so its incoming parity row is z^i(1+z)^u. Write S_g for the signed sum of downstream paths from the gate to the final cell, not including its own gate sign (including it instead makes no difference to the statements). Toggling a gate multiplies each path through it by −1. The first difference of the final coefficient row is −2 times the signed path ledger of all paths through that gate.

Fix r≥2 as a precision exponent and let I consist of gates with 2^(r−2) dividing S_g. Equivalently each isolated response is zero modulo 2^(r−1): the incoming coefficient row is primitive at 2 since its parity polynomial is nonzero. **Toggle any subset J of I at once. The difference modulo 2^r is the sum of the isolated differences, all computed at the original signs.** To see this, on each path expand its multiplier as ∏_(g∈J on path)(1−2). An interaction specifying two or more gates contributes a factor (−2)^k, k≥2. If the specified set occurs on any path it has a unique last gate h. Summing the entire downstream portion factors out S_h, irrespective of the earlier gates. Each such term is zero mod 2^r by definition of I. This is an equality of coefficient rows over the signed transport; it does not assume that these sign edits are available by perturbing primes.

At r=3, I is independent of the reference signs, because S_g has the parity of the unsigned binomial downstream count N_g. For a fixed signed reference the exact set of simultaneously reachable divided mod-eight responses is therefore the linear span of Euler's activated masks. There is no additional cross term on this edit set.

## A small Boolean circuit for the activation

Let n=P−1−u and N_g=binom(n,i) even. If e_h marks whether a strictly downstream gate is negative, then
$$
S_g/2 \equiv N_g/2 + \sum_h e_h
     \bigl(\#\{\text{paths from }g\text{ through }h\text{ to the output}\}\bigr)\pmod 2.
$$
In fact negative-path parity is the XOR of marked contributions on all paths. For h=(v,j), the final parity factor equals binom(v−u,i−j)·binom(P−1−v,j) mod 2, with binomial coefficients outside their range interpreted as zero. Both factors are read by Lucas's submask test. In particular a downstream gate already invisible mod four cannot change anyone's activation. This is the exact sparse link between the mod-four live bank and the next digit, stronger than merely recording one signed downstream count independently at each gate.

## Full reachable span over signed references

Let P=2^d, d≥2. Take the union of the attainable divided mod-eight masks over all references, and then its linear span. This span is exactly the even binary subspace supported on the **interior sources** 1,…,P−2, of rank P−3. This is a statement about the combined span; we do not claim one common reference attains it for all d.

The upper bound holds for every reference: an invisible gate has 0<i<n because the endpoint binomial coefficients are odd, and u>0 since row P−1 consists of odd coefficients. Its parity mask z^i(1+z)^u therefore vanishes at both source endpoints and has even weight. At the positive reference the [slice theorem](https://github.com/eliottcassidy2000/math/blob/e805a640ec57152058600bbad57676306cc64388/research/gilbreath-mod-eight-inactive-gates-hamming-slices.md) supplies every even within-slice mask. To join consecutive interior slices use u=3 and i=1+8t for 0≤t<2^(d−3) if d≥3. These gates are invisible since i shares a one-bit with u while n is its binary complement. The four incoming positions are 8t+1,8t+2,8t+3,8t+4. Their parities in Hamming-weight slices are odd precisely at weights wt(t)+1 and wt(t)+2. Each such gate can be activated in some reference: if not already active, flip the single strictly downstream boundary gate (u+i,0). There is exactly one path from g to that boundary gate (all i steps decrement), and one from the boundary gate to the output, so the activation changes by one. As t ranges these responses join every consecutive pair of interior Hamming weights. Adding them to the within-slice span leaves just total parity on the interior. For d=2 the sole nontrivial interior slice already has the claimed dimension.

**Smallest cross-slice example and simultaneous rank.** With P=8, set just the downstream gate (4,0) negative. Then (3,1) has N=4 but S=2 and produces mask {1,2,3,4}, odd in slices of weights one and two. It follows there really is transport across Hamming weights in the signed model. The activated invisible masks at this reference are
$$
\{3,4\},\ \{5,6\},\ \{3,5\},\ \{1,2,3,4\},\
\{2,3,4,5\},\ \{1,2,5,6\}.
$$
The first three span even masks on {3,4,5,6}. Combining the fourth and fifth with {3,4} gives {1,2} and {2,5}, completing a five-dimensional span. By the simultaneous theorem, all 32 even interior masks occur in this same reference. At P=4 there is only one interior Hamming-weight slice, so no cross-slice transfer is possible.

## Archive transfers

* [Tournament Gray walk](https://github.com/eliottcassidy2000/math/commit/71d6ef86bb8a3e8fdaf135c4d1a8e6b2952faf88) separates an isolated flip from a long change of state. Here a last-gate valuation proves when the isolated effects actually compose.
* [Circle section chip-firing](https://github.com/eliottcassidy2000/math/commit/53a5268c6589f105c523e8479e3aad4d4f0014b6) retains neighboring transfers before taking an occupancy quotient. The activated four-point move is balanced globally but not in the finer weight-by-weight quotient.
* [Gaussian deletion bank](https://github.com/eliottcassidy2000/math/commit/d4211785cf2b40e1250a2f242e9d486b3781acb2) finds an exact obstruction in normalized valuation rather than a coarse divisibility list. Here dividing S by two, and reading the resulting parity from the live downstream gates, is the corresponding exact normalization.

The signs above are fixed linear transport data. None of these statements rules out a violation at the actual Gilbreath prime wall.

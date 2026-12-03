# A third-gap test: golden eleven, packing capacity, and an optimal smooth CRT bank

## 1. Address the unknown, not a presumed partner

Chan–Pak asks for all positive odd Hamiltonian-path heights other than 7 and 21. The old two gaps have q=(H−1)/2 addresses 3,10 and m=(H+1)/2 addresses 4,11. A new missing height h contributes exactly the consecutive pair of *notations* ((h−1)/2,(h+1)/2), not two new heights. By the [inherited two-prime-lane reduction](../session142_tournament_odd_spectrum_20261102/minimal_gap/PROOF.md), the least extra gap would be a prime p≠7 or 7p for a prime p≥5 different from 7. In brief, the spectrum is multiplicative by the ordered join, the arithmetic atoms after removing 7,21 are these two lanes together with 49,63,343, and the latter three are already realized. This does not force both p and 7p to fail, and no pairing with 3h is implied. Even a multiplicatively closed abstract spectrum missing only one extra large prime (or only one extra 7p) satisfies these multiplication rules.

The septuple lane is exactly the continuation of the original address columns, q≡3 and m≡4 modulo 7, while a new prime beyond 7 necessarily lies on another column. In q-coordinates multiplication of the actual height by 3 is q↦3q+1. This sends 3 to 10, and sends 10 to 31, where height 63 is known to be realized. Thus the persistent *column* does not propagate the old gap as a dynamical orbit.

## 2. Two unrelated kinds of sharpness at eleven

[October square-packing routing](../eleven_squares_routing_bridges_20261007.md) keeps the marked contact-family lattice (I+wQ)(4I−Q)Z², its clearance functionals, and its mark, with Q=[[0,1],[1,1]], Q²=Q+I. The [separate formalized optimality proof](https://hexagonmath.org/pdf/2611.00359v1) uses global subdivisions and local isolation, not only this marked torus. The [older October octic analysis](../square11_octic_langlands_collatz_20261006.md) detects an S8 field for the optimum side, approximately 3.8770835900. The five- and ten-square optima use the sqrt(2) geometry, while the golden ratio is an eigenvalue of the contact *transfer*: none of this says the eleven-square optimum belongs to the golden quadratic field.

Here is the exact shared integer clock:
\[
 Q^5-I=2I+5Q=(4I-Q)(I+2Q), \quad\det(I+2Q)=-1 .
\]
Thus the fixed-five-step lattice and the bare contact period lattice have exactly the same underlying sublattice, not just index 11. Under the residue map (a,b)↦a+4b the quotient is F11; Q acts by 4, and its inverse by 3. The latter is exactly the orientation cycle obtained in the [saturated signed-triple fibre](../pair_triple_address_rigidity_20261203/README.md): its recurrence I−S−S² forces determinant −11 and multiplication by 3. This matches a specified integer coordinate, not a match between shapes of squares and physical tournament vertices.

One extension over all powers: let L_k=(4I−Q)^k Z². A Hensel root φ_k≡4 mod 11 of x²−x−1 gives the surjective evaluation (a,b)↦a+φ_k b mod 11^k. The lattice lies in its kernel, and both have index 11^k, giving Z²/L_k≅Z/(11^k). Since v_11(φ−4)=1 (the value of the polynomial at 4 is 11 and its derivative is 7), φ^5−1=(4−φ)(1+2φ) has valuation one. Binomial lifting gives multiplier order 5·11^(k−1). At each nonzero valuation shell there are exactly two multiplier orbits, interchanged by negation. Hence there are precisely 2^k circulant tournaments invariant under this lifted golden action, one directional choice per shell. Their actual Hamilton counts are all divisible by **5·11^(2k−1)**: the translations and multiplier form an affine automorphism subgroup of that size acting freely on the words. In particular even this all-level geometric clock cannot directly hit any of the large prime or seven-times-prime lanes. At level one H(Paley11)=95095=55·1729, as the divisibility predicts. This section is an arithmetic tower of a lattice quotient, not a claim about a tower of optimal packings.

## 3. A new exact result: every finite wheel phase occurs

For every M=2^a3^b5^c7^d11^e, every odd-compatible residue modulo M is the height of an ordinal join of copies of **ten fixed tournaments**, of orders at most seven. Here odd-compatible means odd residues if 2|M, and all residues if M is odd. Each such residue has arbitrarily large realized heights. This extends the [earlier 2,3,11 alphabet](../chanpak_tiling_viewpoint_20261123/CRT-SHARP.md) by adding independent channels for 5 and 7. No strongness or transitive-precedence requirement is imposed on the joins.

Use six unit heights (13,17,19,23,29,37). In the two binary coordinates modulo 8 and discrete logs relative to bases 2,2,3,2 modulo 9,25,49,121, their rows are
\[
 (0,1,2,19,33,101),\
 (0,0,3,13,25,49),\
 (1,0,0,18,35,83),\
 (1,1,5,11,38,70),\
 (0,1,1,2,18,17),\
 (0,1,0,9,32,42).
\]
The six cyclic factors have orders 2,2,6,20,42,110. On the columns divisible by each respective prime ℓ=2,3,5,7,11, these rows have full rank 6,2,2,1,1 modulo ℓ. To lift to arbitrary powers, a prime-order character of a local unit group factors through modulus p² for odd p, or through 8 for p=2. For odd p this follows from the cyclic principal-unit group by binomial lifting (prime-order characters are trivial on its p-th powers), and for p=2 the units that are 1 mod 8 are exactly the squares in the unit group. Any proper subgroup of a finite abelian group is killed by a nontrivial character to a prime cyclic group in the quotient. So the rank check proves these six heights generate all unit residues in every tower. Nonnegative powers suffice because the groups are finite.

Use four valuation heights 3,5,11,91. The last is 7·13, so at the four tracked odd primes these are exactly the four standard valuation vectors. First multiply the needed truncated valuation heights, then choose a correcting unit by CRT in the nonsaturated local channels. Since ordered joins multiply literal path counts, this is a construction of real tournaments in every residue, not a modular feasibility relaxation. Repeat a period of a unit generator to get arbitrarily large ones. The audit independently generates all 13,860 odd residues modulo 27,720 using the ten witnesses.

**Packing lower bound for every fixed ordinal alphabet.** A unit residue requires only unit blocks. The unit quotient modulo squares has rank six at 8·3·5·7·11, giving six independent unit slots. Valuation one at exactly one tracked odd prime, with all other tracked primes units, requires a separate seed for each of four primes, by additivity and nonnegativity of valuations. So ten is minimal. The maximum seed order must be at least seven: at order ≤6 the exact maximum H is 45, and none of 7,21,35 has the needed valuation-one-at-7 pattern with the other tracked primes units. At order seven the height 91 has that pattern. The sum of seed orders is at least 54: the only nontrivial unit seed height through order five is 13, so the six independent unit seeds cost at least 5+5·6; and the four single-valuation seeds need at least 3,4,5,7 vertices. The supplied seeds attain every bound simultaneously. The small spectra are certified by enumerating fixed Hamiltonian charts, which cover every class.

Consequently no arithmetic progression of odd heights, with period drawn from these five primes, can consist entirely of missing heights above some threshold. This does not claim that all large heights occur. Even all finite congruence tests, with no primes excluded, are compatible with isolated holes: an abstract multiplicative monoid obtained by deleting just one extra prime besides 7 and 21 would retain all eventual phase classes. The capacity argument mirrors the distinction in square packing between independent local contact constraints and one globally legal placement; it does not use the optimal packing as a tournament theorem.

## 4. Niche detour: the reciprocal-prime budget of the remaining search

The June [history miner](../repo_history_niche_topic_miner_codex_20260629.out) surfaced Meissel–Mertens and the July [Lonely Runner near-resonance reflection](../../../07-reflections/near-resonance-count-through-mertens-and-hadwiger-kps-S93.md) warned against assuming cancellation. The transferable idea is to count the unresolved candidates positively, not infer exact coverage from a good residue table.

If the two arithmetic lanes alone are used, the potential first-extra-gap list up to X has exact size π(X)+π(X/7)−5 for X≥49. The positive reciprocal mass is
\[
 \sum_{\substack{p\le X\\p\ne2,7}}\frac1p+
 \frac17\sum_{\substack{p\le X/7\\p\ne2,3,7}}\frac1p
 =\frac87\log\log X+C+O(1/\log X),
\]
where C=(8/7)B_1−1/2−1/7−(1/7)(1/2+1/3+1/7), using [Mertens' reciprocal-prime theorem](https://arxiv.org/abs/math/0504289). Deleting any certified finite initial interval only changes C. The sevenfold lane adds one seventh of a prime lane by either asymptotic counting or reciprocal weight, not a second full-density population of composite targets. These are candidate counts, never actual missing-height counts. This separates two interesting experiments that were getting conflated: an optimal complete phase bank, which is optimal above, and a positive **absolute landing** census for the sparse arithmetic lanes, which remains the proof target. Strong realization needs an extra operation not supplied by the ordinal bank.

Run node audit.js for the modular rank test, small-order seeds, order and cost lower-bound data, explicit residue closure, and integer packing-lattice identity.

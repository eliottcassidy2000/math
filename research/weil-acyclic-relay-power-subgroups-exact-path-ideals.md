# Generated power subgroups of an acyclic mixed-height relay

For G=1+J in an acyclic relay graph, define G^(p^e) as the subgroup **generated** by p^e-th powers, not the set of single powers. There is exact equality

    G^(p^e) = 1 + sum_(j=0)^e p^(e−j) J^(p^j).

Thus a path of length L and cost c contributes the endpoint ideal of valuation c+max(0,e−floor(log_p L)), saturated at the target height. All endpoint minima can be realized independently. This strengthens the [exact exponent test](https://github.com/eliottcassidy2000/abstract-structures/blob/e7b3ba21f269741cf7be1e25159c765da1f35a19/abstract-concepts/acyclic-relay-exact-power-exponent.md): powers may not themselves have the longer endpoint entries, but products and conjugations of powers can. This remains an internal subgroup calculation, not a new ordinary-Aut stopping law.

## Upper bound

The ring sum in the formula is an ideal. In (1+x)^(p^e), the coefficient at degree L with 1≤L≤p^e has valuation e−v_p(L), from binom(p^e,L)= (p^e/L)binom(p^e−1,L−1) and the fact that the latter binomial is prime to p (reduce (1+z)^(p^e−1) mod p). In particular it belongs to the displayed term with j=floor(log_p L). All larger binomial terms are zero. The ideal contains every generated power.

## Lower bound and independence

Induct on the length L of a chosen simple path, proving that the elementary endpoint shear at the claimed valuation belongs to the power subgroup. If L=1 this is an elementary p^e-th power. If L=p^j≤p^e and j>0, put x equal to the sum of the primitive arrow maps of the path. The endpoint of (1+x)^(p^e) has valuation exactly c+e−j, unless that target ideal is already zero. Its other entries are proper subpath contributions. By induction their elementary inverses lie in the generated power subgroup. Eliminate them in increasing subpath length. Every entry used in these eliminations has cost at least the corresponding subpath cost plus e−j+1: a proper subpath has length below p^j, and corrections are products of such entries. In particular any alteration of the full endpoint has valuation at least c+e−j+1 and cannot cancel the first retained digit. The single remaining block therefore generates the whole claimed endpoint ideal by taking integer powers.

For intermediate lengths, or L>p^e, use the prefix of length p^min(e,floor(log_p L)). Commute its isolated endpoint shear successively with the remaining elementary arcs; the power subgroup is normal, so this stays in it and multiplies the primitive coefficients. Acyclicity removes the reverse products. If the desired final coefficient is nonzero, no earlier composition was zero; coefficients that vanish at a given modulus cannot revive under a homomorphism. This attains the claimed valuation. Finally the elementary endpoint ideals generate 1 plus the displayed sum by triangular elimination, as in the [upper-center analysis](https://github.com/eliottcassidy2000/math/blob/15fdcefaceb36e5863e2f04a50954b79b164ea32/research/weil-acyclic-relay-upper-central-two-ended-path-test.md).

## Combined filtration

For completeness define D_n as the product of the generated p^j-power subgroups of γ_i(G) over i p^j≥n. Then

    D_n = 1 + sum_(k≥0) p^k J^ceil(n/p^k).

Indeed γ_i(G)=1+J^i by the [lower-central path law](https://github.com/eliottcassidy2000/math/blob/3e63219b42aefd0270f97024058103b91a8f0569/research/hardy-directed-relay-lower-central-all-path-length-filtration.md). The same power proof applies to the acyclic coordinate ring J^i, taking its endpoint ideals as primitive arrows. A resulting term p^(j−l)J^(i p^l) is contained in p^k J^ceil(n/p^k) with k=j−l; choosing l=0 shows every term of the desired formula occurs. The filtration adds `max(0,ceil(log_p(n/L)))` valuation to a path of length L. This is distinct from the [iterated Frattini filtration](https://github.com/eliottcassidy2000/math/blob/18a769b4a4095bc4f83aca0105fc93282c779f49/research/weil-acyclic-relay-derived-and-frattini-exact-clock.md), where commutator branching instead doubles the length.

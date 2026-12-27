# Exact Hamilton-count context equivalence for a tournament module

Fix a modulus 2^k. Write W_r(G)=r!P_r(G) for the number of ordered covers of a nonempty tournament G by r nonempty directed paths, and V_r(G)=(r−1)! W_r(G) modulo 2^k. A context is any finite quotient tournament with a named place for a single module, and with ordinary singleton or fixed tournament replacements at all other places. The quotient consisting only of the named place is allowed.

**The exact H-only equivalence is equality of all V_r.** It suffices to keep indices satisfying v2(r!)+v2((r−1)!)<k. A fixed triangular bank of contexts recovers every surviving V_r, so this is an exact quotient, not a claim that its coordinates are independent. In particular it generalizes the excursion divisibility that removes the hidden physical slot at modulus 32.

## Every context factors

Regard all outside vertices as individually named. A Hamilton path in the context with r maximal runs in the module projects to a word with r copies of the module symbol, together with distinct outside vertices. There are r−1 nonempty intervening excursions between consecutive module visits. They are freely permutable: each starts with an arc leaving the module and ends with an arc entering it, and its inner arcs are unchanged. The excursions use disjoint outside vertices, so permutation is free. Keep the outside prefix and tail unchanged. Each word contributes W_r. Thus its coefficient is a multiple of (r−1)!, and the full context read factors through V.

## Matching-port hosts separate the coordinates

For r≥2, use a host with two outside shores A={a_1,...,a_(r−1)} and B={b_1,...,b_(r−1)}. Inside shores use the increasing transitive order. The marked module points to A, and B points to the module. Across the shores the only A→B arcs are a_i→b_i for matching labels; all other cross arcs point B→A.

Every excursion must use at least one A vertex and one B vertex, so no word has more than r module visits. If it has r, all outside vertices are used in its r−1 excursions and there is no outside prefix or tail. Each excursion must be exactly its matching pair. There are exactly (r−1)! orders of those pairs, so the coefficient of V_r is one. The r=1 host is the identity, reading V_1=H. Subtract earlier rows to read V_r, with no division in the modulus. As integer coefficients of W_1 through W_r, the first six rows are
```
1
3,1
13,10,2
91,101,44,6
877,1250,822,240,24
10883,18885,16384,7332,1560,120
```
They were also reproduced by a subset DP of named outside vertices, last symbol and module visit count. The proof of the diagonal is independent of these checks.

## Recursive evaluation without an expanded module

For a quotient with several modules, count each full quotient word with r_i runs of module i by A_Q(r), grouping over all words with the same run vector. The exact product weight for that vector is A_Q(r)∏ W_(r_i)(G_i). For each fixed i, the integer A_Q(r)∏_(j≠i) r_j! is divisible by (r_i−1)!. To see this, decorate every other module's run slots with distinct labels; now the i-excursions are nonempty and distinct by their labels, so their free permutation proves the divisor. This divisibility is asserted one index at a time; no joint product divisibility is needed.

Choose any integer representatives w_i which are multiples of r_i! and satisfy (r_i−1)! w_i=V_(r_i)(G_i) modulo 2^k. Such choices exist and can be found by solving a single linear congruence per index. Replacing one choice at a time in A_Q(r)∏ w_i cannot alter the value modulo 2^k by the preceding integer divisibility. Terms with any index past the factorial cutoff are already zero, because their true W_(r_i) is divisible by r_i!. Thus a quotient run bank plus just the child context registers computes H without expanding the modules. To compute the new context register itself, append each of the matching-port test hosts to the quotient, flattening the new singleton sites, and apply the same evaluation and triangular extraction.

The theorem concerns ordinary Hamilton-path counts, and makes no exact integer extremality or minimal bit-count claim beyond separating actual V-states.
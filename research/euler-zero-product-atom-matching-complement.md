# Exact zero-product matching for divisor atoms

[Hadamard's product-edge test](./hadamard-floor-duality-cubic-zero-strata-divisor-balance.md) separates the balanced shapes p³ and p²qr. [Zero-row profiles](./euler-floor-staircase-divisor-row-quotient.md) give the other view of the table, where row labels are gcds. Here use **additive-order labels**: a residue with order d has gcd n/d, so converting the marks uses divisor complement.

For arbitrary composite n put the prime divisors on one side and nonsquarefree proper divisors on the other. Put the edge ℓ–d exactly when there is a zero-product pair with these additive orders. The edge criterion is ℓd|n: residues of the given orders have respective truncated prime valuations given by n/ℓ and n/d, so their product vanishes exactly under this condition, independent of the representatives.

The maximum matching has size
```
# { prime ℓ | n : n/ℓ is nonsquarefree }.
```
In fact ℓ can have any neighbor only if its greatest admissible divisor n/ℓ is nonsquarefree. For every ℓ satisfying that condition, match it to n/ℓ itself. These neighbors are distinct, so all nonisolated atoms can be matched simultaneously. There is no further Hall obstruction in this unweighted graph.

Consequently:
- If n is squarefree every prime is isolated.
- If n=p² times a squarefree number coprime to p, only p is isolated.
- For every other nonsquarefree n all prime atoms match.

On F=U+S shapes this yields the empty prime case, the exact match p–p² on p³, and the two complementary edges q–p²r, r–p²q on p²qr. In the last case the tag p→p² from the divisor-balance bijection is valid as a count but cannot be a zero-product edge on additive-order labels; no alternative target can repair it. Allowing the two-copy table to switch from order to gcd on one side supplies a different graph, not a repair of this one.
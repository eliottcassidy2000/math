# A logarithmic address pool is not a logarithmic total active shield

Start from the [active witness definition and address bounds](https://github.com/eliottcassidy2000/math/commit/29c913598c062f67fca9380acd08d29c03397964), the [incidence entropy bound](https://github.com/eliottcassidy2000/math/commit/65f091afca939c195bbe8cdf5df2ba709912d474), and the [shared-helper construction](https://github.com/eliottcassidy2000/math/commit/d7a69230b6e56fe51c4d7666292a1911c47e02b9). A helper serving several tips does not create a row–tip witness, so it need not enlarge the role-specific address pool. But it **is** an active exterior vertex in the original sense, since it meets at least two grid sites. The two measurements can be separated rigorously.

Let the host have exactly one page per old edge and contain the ordinary induced private-tip grid as an internally one-page subgraph. Write A for the number of exterior vertices meeting at least two grid sites, L for the number of remaining exterior vertices, and M for the number of active-to-grid incidences. Each such incidence has a unique old page with exterior third vertex: a grid third vertex would give a grid edge a second page. Among the exterior edges whose page tip lies in the grid, the active–active subgraph is triangle-free, since any triangle there would be an extra page on each of its edges. Each such active–active edge accounts for two incidences; a nonactive helper can account for at most one, since it has at most one grid neighbor and its edge to that neighbor has only one page. Therefore
`M ≤ 2 floor(A²/4)+L.`
This uses no restriction on the exterior graph other than the old one-page condition.

Now fix a row address pool R of size N, and let M_R sum its incidences to the hb grid tips. For each address vertex x, all page partners for its tip edges are distinct (otherwise the single old edge from x to the partner would get two pages). There are at most A−1 active partners for x. Every nonactive partner can support at most one of the M_R incidences globally. Thus also
`M_R ≤ N(A−1)+L.`
With the near-minimal address size N=(1+o(1))log₂ h, the incidence entropy bound gives M_R≥(1/2−o(1))N hb. It follows that:
- if the **total** active pool is logarithmic in h,b, the shield needs Ω(hb log h) nonactive helpers as h→∞ (when the row pool is near minimal);
- if the physical shield has only O(hb) outside vertices, then the **total** active pool satisfies A≥(1/2−o(1))hb, even though the designated row address pool can still be logarithmic.

Shared induced-matching helpers make the second alternative possible; they do not evade the first alternative. The result is a tradeoff within the marked shield problem, not an extremality claim for Erdős #600.

## Fixed multiplicity κ≥2: near-minimum addresses with a log-log physical factor

The [distance-κ address construction](https://github.com/eliottcassidy2000/math/commit/29c913598c062f67fca9380acd08d29c03397964) uses central constant-weight codes with directed differences at least κ. For a row pool of h addresses choose N at the optimal asymptotic width log₂ h+(κ−1/2)log₂log₂ h+O_κ(1), using the power-sum fiber from that construction. Then binom(N,w) is O_κ(h N^(κ−1)) for center weight w.

For an incidence (word S, bit v∈S), an eligible helper color is a set T of size w+κ−2 with S−{v}⊆T and v∉T. There are Θ_κ(N^(κ−1)) eligible colors. All incidences sharing a color form an induced matching: two distinct witness bits are excluded from each other's words, and a repeated witness bit would mean their punctured words both sit in T, forcing directed difference ≤κ−1. Color separately for each fixed column of the tip grid; use the complemented code for the row-site incidences. Every helper therefore has an independent set of grid neighbors of a single kind, and the only relevant witness–site edges inside its neighborhood are its own matching, as in the multiplicity-one proof.

Sample colors independently with probability min(1,c_κ log N/N^(κ−1)). There are O_κ(h N^(κ−1)) possible colors, so their expected number is O_κ(h log N). Choose c_κ large enough that an incidence is missed with probability at most N^(−2). There are O(hN) incidences, so the expected number not covered is O(h/N); give each missed incidence a private helper. A deterministic choice with the same total upper bound exists by averaging. Assign each covered incidence to just one of its sampled colors before adding helpers.

The column address pool is symmetric. Add the κ extra shield vertices on each of the three independent sets and support those with private tips if needed. Thus with row/column address counts each optimal up to O_κ(1), the physical exterior size is
`O_κ(hb [1+log log(2+h)+log log(2+b)])`
(after using a positive logarithmic convention at small sizes). The kappa-one exact puncturing construction needs no log-log factor. Removing it at higher multiplicity remains open here. The active-count lower bound above continues to apply to this construction: shared helpers are not uncounted total active vertices.

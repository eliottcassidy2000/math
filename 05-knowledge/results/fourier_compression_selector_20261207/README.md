# Which coordinates can a tournament selector actually forget?

## Inspiration, not a dependency

The [Vohra Duality abstract](https://ieeexplore.ieee.org/abstract/document/11717448) suggests putting a local combinatorial Hamiltonian in a Fourier basis and trying to retain only a small exact state. We use that question, not the claimed complexity theorem; the [Clay Mathematics Institute](https://www.claymath.org/millennium/p-vs-np/) lists P versus NP as unsolved. No assessment of the full proposed proof is made here.

There is a simple distinction worth carrying across. A 3-CNF clause-violation function has at most eight Walsh terms. Yet take k disjoint positive three-variable clauses. Their joint satisfaction indicator is the product of the k indicators 1 - Π(1+s_i)/8, with s_i=+1 encoding false. Every one of its 2^(3k) Walsh coefficients is nonzero: the eight coefficients in each disjoint block are nonzero and tensor together without collisions. The cost (sum of violations) is sparse; its zero-set indicator is not. This easy SAT family is not a hardness example. It separates sparse operators, Fourier support of the answer, and fast algorithms, which are three different claims.

## All-order obstruction: only global reversal survives a uniform parity quotient

Let x be the reversal bits of the labelled complete graph, m=binom(n,2), n≥3. Work over Q or Z/q for any odd q≥3. Write H(x) for the ordinary Hamiltonian path count, interpreted in that ring. Then:

    H(x+t)=H(x) for all x    iff    t is zero or reverses every edge.

In particular any fixed binary-linear sketch Lx from which the count (even just H mod 3) can always be recovered must have at least m−1 output bits. This is a restriction on **uniform binary-linear sketches of labelled arcs**, not on nonlinear compression, algorithms, unlabelled encodings, or special hosts.

**Coefficient proof.** The inherited forest expansion is [THM-4757](../../../01-canon/theorems/THM-4757-linear-forest-loop-expansion-of-hamiltonian-paths.md); compare the quadratic chart in [THM-163](../../../01-canon/theorems/THM-163-H-walsh-hadamard-structure.md). For a frequency S of unordered edges, the coefficient is zero unless S is a vertex-disjoint union of paths, each with even edge length. When this condition holds, it is

    hat H(S) = sign(S) · 2^c (n−|S|)! / 2^(n−1),

where c counts the nonempty components and sign(S) comes from the increasing-label edge convention. To see this, expand the product of the n−1 oriented-edge tests for each vertex ordering. Contract the specified path blocks: there are (n−|S|)! orders of the blocks, including isolated vertices. Each nonempty block may be read in either direction. The two signs agree precisely for an even-length block. This calculation makes the odd-modulus boundary explicit: for general S the factorial can vanish in the chosen ring.

**Use the top degree, not the quadratic degree.** For odd n take every undirected spanning path; for even n take every undirected path on n−1 vertices plus the isolated leftover vertex. In either case all these coefficients are signed powers of 2, hence units modulo every odd q. Any incident pair of edges ad, cd is the symmetric difference of two such supports: use an ordering starting a,c,d and swap its first two vertices. Thus every translation fixing H has t_ad=t_cd. The line graph of the complete graph is connected, so all edge bits of t agree. Conversely reversing the whole tournament reverses every path. Fourier inversion is legal modulo odd q because 2 is a unit. This is why the claim still holds when quadratic coefficients vanish, for instance modulo 3 on sufficiently many vertices.

Over Q there are at least n!/2 nonzero modes even at top degree, from the above paths alone. That is also a lower bound on the dimension of the span of all arc-translation copies of H, since character projection is a linear combination of translations. It does not rule out compact implicit representations.

## What can be saved for a physical selector

The [window-color transfer](../metagraph_generating_functions_retained_memory_20261207/README.md) legitimately forgets the first bit in every active chord strip and every unused chord. This works for that readout, because it factors through reflected XORs. It is not a compression of the unrestricted count. The following gives a way to find the right quotient after imposing **actual legal continuations**, in the spirit of the [Session 72 affine Fourier audit](../session72_even_graph_unifying_carriers_20261026/session72-even-audit/REPORT.md).

Suppose a bank of physical tournaments is x=x0+By+Cz, with y the proposed source/address bits and z the allowed exterior/continuation bits. All arithmetic on bits in this parametrization is binary. For any readout H, group its coefficients by the pair

    (u,v) = (BᵀS, CᵀS),    a_(u,v) = Σ hat H(S)(−1)^(S·x0),

where the sum ranges over S with that pair. The smallest exact **fixed linear source sketch, reusable for every z**, has rank

    dim span{u : some a_(u,v) ≠ 0}.

Indeed, admissible forgotten moves are exactly its orthogonal complement by Fourier inversion in the joint variables. The result also holds over odd residue rings; invertibility of 2 suffices. There can be real cancellation inside a pair, but separate mixed modes with the same u and different v can cancel at z=0 without cancelling on other exteriors. This distinction explains why a neutral move at one height can fail upon recontacting.

For exact absolute-window placement take the count over Q. An address bank is an exact affine signed repair, uniformly over its allowed exteriors, iff a_(u,v)=0 for every |u|≥2. If the intended step at bit i is an exterior-independent +2, the singleton coefficient must be −1 at v=0 and zero on all other exterior characters (bits encoded by 1−2y_i). Retain the whole baseline a_(0,v): no absence of mixed terms makes that baseline equal to a prescribed target.

A cheap sufficient structural test precedes any transform: in the directed graph that permits both directions on editable edges, list only the bundle indices queried by a possible spanning directed path. If a path can consult at most one source bundle, H is a sum of unary source responses, so all |u|≥2 vanish for every exterior. More generally consultation of at most r source bundles certifies source degree ≤r, independent of exterior complexity. This test is sufficient, not necessary; cancellation after grouping can do better. Once degree is certified, values on source masks of weight ≤r determine the source polynomial by subset Möbius inversion at any fixed exterior. Thus degree one genuinely reduces the checks from 2^k to k+1. A uniform version still needs proof for the allowed exteriors, or a separately certified exterior degree bound. For Chan–Pak the productive next test is to choose the legal exterior family *before* minimizing the quotient, then solve the remaining absolute baseline inequality; neither modular coverage nor a clever transform gives that for free.

## Check

Run python3 check.py. It enumerates every labelled tournament for orders 3–6 via path subcubes, transforms the exact counts, checks each coefficient against the independent edge-set formula, and row-reduces the top modes over F2. The columns n / support / top support / top binary rank are 3/4/3/2, 4/13/12/5, 5/91/60/9, 6/511/450/14. An equivalent integer JavaScript replay was run on these four orders. These are controls for the all-order proofs, not evidence of universal coverage.

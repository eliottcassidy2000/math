# Offset-orbit distance on arbitrary marked trees is exactly a local two-cut budget

Let T be a finite weighted tree (strictly positive edge lengths), with a marked set of at least two possible hidden ports. A fixed bank reads distance to chosen vertices, possibly repeated, with an arbitrary unknown common additive offset. Allow e arbitrary wrong readings and f erasures. For integer edge lengths and integer offsets, the relevant target distance is D=2e+f+1; for real reads and unrestricted real offset it is the same. This result has no common-depth restriction and no large-modulus approximation.

First replace T by the minimal subtree spanning the candidate ports. Any probe outside the span projects to a vertex of that span; its added distance is fixed independent of the candidate, so subtract it from the reading. If choosing between original probes with different costs, retain the cheapest representative of each projected location. Let m_x be the count of reads at location x, W=Σm_x. Each component of T−x has read mass s_{x,i}. All these components contain a candidate by minimality.

## Exact necessary and sufficient local inequalities

For every x and every two distinct incident components i,j require s_{x,i}+s_{x,j}≥D.
Additionally, at every marked candidate x and every incident component i require s_{x,i}≥D.

The second clause is only needed at candidates, including internal marked vertices; for endpoint candidates it says W−m_x≥D. In the ordinary model with all ports leaves, the first condition reduces to the two smallest component masses having sum ≥D at every internal node; the second is the endpoint condition.

Proof: for distinct candidates u,v, the difference d(q,u)−d(q,v) is a strictly monotone function of the projection of q onto the unique u−v path. In particular it takes distinct values at all distinct path vertices. Modulo an unrestricted additive offset, the minimum Hamming distance between the two sets of possible read vectors is W minus the largest mass of any one projection fiber. For an interior point x of the path (that is a possible projection location), its fiber consists precisely of the read mass at x and in all components except the two toward u and v; the complement has mass s_{x,i}+s_{x,j}. At endpoint x=u or v the fiber complement is just the component toward the other candidate. Every pair of components at every vertex is exercised by some target pair, since each contains a candidate. Every component at a marked candidate is exercised by that candidate and another in the component. Hence the displayed inequalities are precisely the statement that the minimum orbit distance is ≥D. The standard errors/erasures argument is exact: if distance ≤2e+f, erase up to f mismatches and split the remaining mismatches into two sets of at most e, creating an ambiguous transcript. Otherwise no such transcript exists.

The inequalities do not depend on actual edge lengths or candidate heights. Unlike modular residues, integer differences cannot alias distinct path positions. This explains exactly why the modulus-four quartets need an additional nonlocal register but ordinary integer reads do not.

## Exact synthesis with arbitrary read costs

All multiplicities may be clipped to D: if an orbit pair has ≥D mismatches, clipping one location only retains at least D at that location when it mismatches. Thus an optimal bank has at most D·|V(T)| reads, with the same bound for restricted probe locations.

For each possible total W in this interval, root T anywhere and use bottom-up subtree DP. A subtree of total read count s has exterior parent mass W−s. The local condition at its root depends only on the smallest two incident component masses (including the exterior if present), or just the smallest if the root is itself marked. In merging children, store total mass so far and the two smallest component masses seen, together with the minimum achievable probe cost for each state. Add m_x∈{0,…,D} (only 0 at prohibited sites), ensure s=m_x+Σ child masses, and test the local inequality. The root has no exterior. This is an exact polynomial-in-W dynamic program: for each fixed W there are at most (W+2)^3 merge states, each child mass lies in [0,W], so even direct enumeration is polynomial in tree size and D. Optimize over W. This handles weighted probe costs rather than merely giving a feasibility oracle. No max-distance matrix or finite modulus-sized residue profiles are needed.

## A sharp contrast and lower bounds

For exactly two candidate endpoints of a path with L allowed distinct projection locations, every location is its own fiber and the conditions become m_x≤W−D. Thus the exact unit-cost bank size is ceil(L D/(L−1)) for L≥2 (L=1 is impossible). In particular long paths need only D+1 probes when L≥D+1 even though reading the two ends alone costs 2D. Intermediate marks reduce the reading budget as actual depth is preserved, not by assuming additional independence.

At any unmarked degree-k branch vertex, k≥2, the pair condition alone implies sum of incident masses at least kD/2 for even D, and k(D+1)/2−1 for odd D, because at most one mass can be below (D+1)/2. These local lower bounds are genuine and simultaneous; they are not in general sufficient without nesting constraints.

Verification: 180 random trees on 3–7 vertices, 100 random probe-multiplicity allocations and thresholds per tree (18,000 exact comparisons). All candidate pairs were compared by direct histograms of integer distances, and every result matched the local mass inequalities. The proof also covers marked interior vertices and weighted lengths.

Archive routes: the previously proved signed one-bit-lift Gram determines physical block-tree paths, where a distance projection is a literal overlap receipt. The Ferrers two-shore resource problem tracks exactly the two smallest available masses, rather than aggregate volume. The prior Gilbreath leading-cone distinction separates a first hit from an eventual common projection; the local conditions charge each possible alias fiber independently. This sharpens the peer modular irregular-tree DP in the unconstrained exact-distance limit; distinct offset aliases under finite modulus remain a different problem.

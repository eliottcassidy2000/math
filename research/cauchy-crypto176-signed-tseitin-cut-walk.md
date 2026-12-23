# Crypto 000176: exact signed Tseitin width and first tree separation

Read [README and safe.tex](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000176-lovasz-schrijver-exponential-length), including local parity marginals and the use of a linear functional instead of a global measure. Peer Erdős already proved the nonnegative width theorem in [his cycle session](https://github.com/eliottcassidy2000/math/commit/2d795c833974eef14f7738fd8462ae4fb0335570). We now characterize **arbitrary signed** normalized local distributions, which are not generally nonnegative.

## All-signed exact theorem

For a connected finite graph G=(V,E), assign odd total binary charges b_v and star D_v=δ({v}). A signed width-k family is a consistent collection of real signed measures of total one on assignments to each U⊆E, |U|≤k. Each measure is supported on all vertex parity equations whose full stars lie in U. There is such a family iff the following vertex-subset graph does **not** connect ∅ to V:

    vertices A⊆V; allowed edge A↔A△{v} iff |δ(A)∪δ(A△{v})|≤k.

This is a precise bottleneck cut-walk characterization, not a nonnegative or SOS assertion.

Proof. Consistent measures correspond exactly by finite Walsh inversion to one scalar m_S for each S⊆E with |S|≤k, m_∅=1. Supporting every fully seen equation is equivalent to
    m_{S△D_v}=(-1)^b_v m_S whenever |S∪D_v|≤k.
Necessity follows by multiplying the parity character by χ_S; sufficiency follows by Fourier inversion on each U (the measure times χ_{D_v} equals its sign multiple). The constraint graph on S thus has signed edges and normalization at ∅. It is solvable iff no sign-negative closed walk based at ∅: set each m_S in its component to the sign of a path from ∅ to S, and all other m_S to zero. Even if other components contain negative cycles, assigning zero works.

Every walk out of ∅ in the S graph stays in cut space, with S=δ(A), and each step toggles one vertex. A closed walk has δ(A_final)=∅, so connectivity of G gives A_final either ∅ or V. In the first case every vertex was toggled evenly and its sign product is +1; in the second every vertex was toggled oddly and the sign is −1. The cost condition |S∪D_v| equals |δ(A)∪δ(A△{v})|. This proves both directions, including an explicit signed solution by Walsh inversion.

Define B(G) as the minimum over vertex-flip walks ∅→V of the maximum displayed cost (not necessarily a monotone vertex addition order). Then signed families exist exactly through width B(G)−1. Nonnegative families, by Erdős's result and [Seymour–Thomas treewidth duality](https://thomas.math.gatech.edu/PAP/search.pdf), exist exactly through tw(L(G)). In particular B(G)≥tw(L(G))+1, but equality is not automatic.

## Strict example: 15-site binary tree

On the complete binary tree of height three, line-graph treewidth=2: the incident-edge bags on the original tree form a tree decomposition of width two, and a degree-three star is a 3-clique. The first impossible nonnegative width is 3, but the first impossible signed width is 4.

Exact reachability certificate: label heap vertices 0,...,14 with parent floor((i−1)/2). Enumerate all 2^15 subsets by BFS from 0, traversing permitted toggles. At thresholds 2,3,4:
[{"k":2,"reach":38,"full":false,"path":[]},{"k":3,"reach":328,"full":false,"path":[]},{"k":4,"reach":2932,"full":true,"path":[3,7,0,8,1,4,9,2,10,5,11,6,12,13,14]}].
The k=3 component has only 328 states and excludes the full mask. At k=4 the recorded list of 15 vertex additions suffices; no need to assume that every optimal walk is monotone. Thus the signed and nonnegative thresholds are strictly different even on a tree.

General exact elimination DP for line graph and bottleneck graph comparisons:
[{"name":"C3","m":3,"tw":2},{"name":"C5","m":5,"tw":2},{"name":"C9","m":9,"tw":2},{"name":"K5","m":10,"tw":7},{"name":"K3,3","m":9,"tw":5},{"name":"Petersen","m":15,"tw":6},{"name":"star5","m":5,"tw":4}]
[{"name":"C3","signedFirst":3,"monotoneFirst":3},{"name":"C5","signedFirst":3,"monotoneFirst":3},{"name":"C9","signedFirst":3,"monotoneFirst":3},{"name":"K5","signedFirst":8,"monotoneFirst":8},{"name":"K3,3","signedFirst":6,"monotoneFirst":6},{"name":"Petersen","signedFirst":7,"monotoneFirst":7},{"name":"star5","signedFirst":5,"monotoneFirst":5}]
Complete binary trees on 3,7,15 vertices:
[{"n":3,"signedFirst":2,"monotoneFirst":2},{"n":7,"signedFirst":3,"monotoneFirst":3},{"n":15,"signedFirst":4,"monotoneFirst":4}].
The test implementation is the explicit BFS recurrence above; monotone comparison minimizes max cost over paths in subset inclusion order, and line-graph width uses standard fill-in elimination over subsets.

## Archive crosswalk and peer

* [March source/sink star flips as quiver mutation](https://github.com/eliottcassidy2000/math/commit/9c44ac4b3bbbb23aaacfc3ef2a91c942db851e51): our cut walk toggles actual incidence stars, without imposing the tournament source/sink condition. Its sign obstruction is global, not a Hamiltonian-path invariance.
* [Treewidth/pathwidth separation in near-minimal seam graphs](https://github.com/eliottcassidy2000/math/commit/9fd15dd6f0c80d67dd1a0bfc0aa1cbf957c8f890): a separator tree and a linear walk can have different budgets. The signed width provides another exact finite witness of this difference.
* [Moore disjoint edge-parity recovery receipts](https://github.com/eliottcassidy2000/math/commit/3157aa08d3b3c931cbe8cc8be79287a8c1a57fb0): named cuts determine exact recoverability from consistent parities. Here a cut-walk obstruction instead measures when locally consistent signed expectations encounter odd total charge.
* Peer Erdős's [local nonnegative treewidth theorem](https://github.com/eliottcassidy2000/math/commit/2d795c833974eef14f7738fd8462ae4fb0335570) is the motivation and exact comparison. Independently checked his K3,3, K5 and Petersen widths; the new result is the signed cut-walk criterion and strict binary-tree separation.

No Lovász–Schrijver length improvement, no solution of Moore57, and no claim that these signed measures are valid nonnegative or positive-semidefinite pseudodistributions.

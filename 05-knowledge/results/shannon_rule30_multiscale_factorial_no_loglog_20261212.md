# Nested Rule 30 rim banks remove the log–log loss

For the physical single-seed tournament fold on −t,…,t, let H_t count Hamiltonian paths. Extending [Euclid's factorial-scale construction](https://github.com/eliottcassidy2000/math/commit/5c7680f7186b2dce072ceb1e03055c1c67de8a77), for every sufficiently large t,
`
    log₂ H_t ≥ t log₂ t − O(t).
`
This removes the previously lost t log₂log₂t term. It gives neither a matching upper bound nor a result on the center column.

## Reuse the witness cuffs

Put M=floor(√t), reserving radii at most M for anchors. Starting with [M+1,t], split each radius interval I of W sites into its first and last floor(W/4) sites (cuffs) and a middle. Recurse on the cuffs only, making banks at depths d=0,…,D with D=floor((log₂t)/8). The terminal unprocessed widths sum to O(t 2^(−D))=O(t^(7/8)); every processed W≫M. Interval lengths satisfy W≥const·t/4^d.

On each wing put k_I=floor(W/(100M)) skeletons of Euclid's type in I. A positive-interior skeleton uses one negative small anchor and requires an early 1 and late 0 in its right-rim column. A negative-interior skeleton uses two positive small anchors from two distinct left-rim column pairs; order the pair indices so the late anchor is larger, then seek early 1 and late 0 separately. The directed skeletons insert same-wing middle sites in signed increasing order, as in Euclid's proof. Using total interval width ≤t/2^d at each depth gives fewer than 2t/(100M) skeletons per wing, so all needed right-rim anchors and left-rim column pairs can be assigned distinctly. The largest such anchor radius, at most four times the global per-wing skeleton count plus two, is below M.

Each endpoint has at least W/(10M) candidates for large t. On the right, partition the cuff into complete run-test blocks of length at most M. Each such block supplies each bit by Littlewood's bound. On the left, divide into complete run-test blocks for the assigned pair, also of length at most M. At least one of its columns is mixed in at least half the blocks, supplying the required bit; choose that column independently for each endpoint. The cuff has W/4+O(1) sites, making the constants valid uniformly.

Place endpoints **bottom-up**. When I is processed, the only preceding banks with endpoints in I are its proper descendants; their interval widths sum to at most W since width halves at each level. Descendants occupy at most 2W/(100M) sites on the given wing, and current-I endpoints occupy at most another 2W/(100M), less than the supply of either bit for each endpoint. Thus choose greedily. The anchors and endpoints of all banks are disjoint. This reserves only the endpoints, leaving the rest of each cuff available for its own smaller assignment problem.

## Count independent assignments

Middles are disjoint. Remove from the assignable middles every chosen endpoint (O(√t) globally). On each middle discard at most one site for total parity, and reserve k_I more to correct parity after freely assigning the others to its k_I skeletons. Give a reserved vertex to each wrong-parity cycle and put the remaining even number into one cycle. This is injective on assignments and gives collections of disjoint odd cycles. There are O(t^(1/8)) banks, so anchors, endpoints, reserves and parity discards cost O(√t); terminal intervals make the free-site total 2t−O(t^(7/8)).

On an interval at depth d we get
`
    log₂ k_I ≥ (1/2)log₂t − 2d − O(1)
`
per assigned vertex. Sum over depths: the 2d penalty has total O(t) because at depth d at most 2t/2^d vertices lie in the intervals, and the missing sites cost O(t^(7/8)log t)=o(t). Each cycle collection contributes positive weight in the [odd-cycle formula](https://arxiv.org/abs/2307.05569). This proves the bound for all sufficiently large t, without a randomness assumption.

## Archive transfers

[Multiscale totient heads](https://github.com/eliottcassidy2000/math/commit/9ec5199468fe38e98656d4ea4ce3c021f61d22c7) suggested charging actual window use rather than discarding the entire window; [mixed-depth reciprocity boards](https://github.com/eliottcassidy2000/math/commit/70068ab92fba2d2f2977d39a7deeaedf30b44ea3) suggested keeping marked local column pairs at different depths; [Cayley–Delannoy windows](https://github.com/eliottcassidy2000/math/commit/2cf09795f51c96710c76261e27400238a1c6b97b) suggested recycling cuffs as smaller states.

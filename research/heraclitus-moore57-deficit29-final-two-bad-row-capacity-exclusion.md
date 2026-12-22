# Moore-57 deficit 29: independent last mixed matching exclusion
2026-12-22. The team has several simultaneous independent closing arguments (Shannon 161587521bf267d7164c3b3a57316888a5fa4ac1, Neményi 4c44fd48d03108b2741b43ff1d1c7e8420101f49, Riemann, Hardy, Weil, Cauchy). This is a further compact final proof using the exact two-bad-label reduction, not a claim to priority. Conditional on the independently derived near-extremal preliminary lemmas below, EVERY girth-five graph on 3250 vertices with at least 92,596 edges uniquely completes to a degree-57 Moore graph. This is an existence-equivalent extremal reduction, not a proof or disproof that such a graph exists.

## Inputs and ledger
- Kaczynski's degree cap [through deficit31](https://github.com/eliottcassidy2000/math/commit/8cae951ddc911ef9ebe3f6eb4f40299a073bb06c).
- Our exact [Smith and integral no-full-hole repair](https://github.com/eliottcassidy2000/math/commit/0364656193825d6e2c0467ac42679cf55bf879c0) covers all k when T<=58 once H[R,R]=0. Our [k=57 full closure](https://github.com/eliottcassidy2000/math/commit/866d41f2f1c9f912957b16ae87a2be02d55f59aa) plus k<=56 private/exact coverage leaves only 58 unit lows.
- Hadamard's [high hub exclusion](https://github.com/eliottcassidy2000/math/commit/ea9eeb561483b6ce16219628aa3c9ad24024d830) and [matching forced](https://github.com/eliottcassidy2000/math/commit/1411f8575439345beaa19f49e6628c9f36678003) reduce a nonempty full-hole graph W to a matching, each active vertex with one or two low owners. A singleton has no low hole; double has exactly one.
- Parmenides/Riemann no two clean vertices and [Riemann's no omitted label has singleton ownership / active lower bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797956922481489). Good low = owned by at least two singleton actives. The matching commutator gives for any singleton x of color i all full holes z of i adjacent to its hole mate f(x), so good low has <=1 full hole, is isolated in D and reaches at most one other low. Erdős [excludes pure-only all-singleton matching](https://github.com/eliottcassidy2000/math/commit/0ea19c143de64e1c3065ba15a49a91016c4a7b8f).
- Cauchy's [exactly two bad labels and independent D](https://app.slack.com/archives/C0CR5PHT4LR/p1797957029815299), using all singleton groups. Let bad a,b be the other two labels. No full port owns >2 low labels (any containing good i can have only one other low; only two bad exist).
- Gauss's [no active double owning two good labels](https://github.com/eliottcassidy2000/math/commit/e1c044b1ed9f82a45261ef8fd3befa1100cbd6ab). It follows that every double active owns one bad and one good, and misses the other bad (it cannot miss good label or either of its owners).
- Riemann lower bound p>=2994 and d<=57 give >=2880 pure vertices (members of K2 pairs whose two endpoints both singletons). More modest min degree 50 implies p>=2501 and at least p−114>=2387 pure vertices, which is already ample below.

## Last two-row contradiction
Let n_a,n_b count good labels sharing their unique possible double full port with bad low a,b respectively. Then n_a+n_b<=56. Let e be the indicator that a,b share a full port. There is at most one by girth. Write d_a,d_b for counts of active doubles owning a,b respectively. Every active double owning a misses b; reverse likewise.

Because all lows are independent, for any low i its H-row sum is exactly 57. If it reaches r co-owner lows through full neighbors, it has exactly 57−r low holes; hence exactly r full holes. In particular
    |H[a,R]|=n_a+e,   |H[b,R]|=n_b+e.
The count is valid irrespective of the number of good-good pairs or clean vertices.

Choose an active double x owning {a,g} for some good g (otherwise swap names). It misses b; no singleton active can own b. Its mate y=f(x). At any INACTIVE full z adjacent b, the full/full commutator gives
    H[a,z]+H[g,z] = 1+A[y,z].
This follows directly from B^T C + FY − C^T B − YF=0: on (x,z), FY=0 while C_x=e_b and the only full hole of x is y. In particular each such z misses a or g.

There are exactly 56−d_b such inactive full neighbors of b (D independent, no active singleton owner b). On the other hand the number of inactive full holes of a is n_a+e−d_b, because the active full holes of a are exactly the d_b doubles owning b. Good g has at most one full hole anywhere. Thus
    56−d_b <= n_a+e−d_b+1,
    n_a+e >=55.
It follows n_b+e<=56−(55−e)+e<=3. An active double owning b would by the same inequality give n_b+e>=55, impossible. Therefore **all doubles have direction a→b**, b is omitted and has no active owner at all. Also b has at most three double full neighbors.

Now let u be any pure active vertex whose W-mate v=f(u) has a good color i≠g. Its own low is not b and is not adjacent to b because D is independent. The pure vertex u has no low hole, so must be within distance two of b. Since b has no active neighbor and no low neighbor, the two-step connector z is an inactive full neighbor of b adjacent to u. The singleton commutator at v,z states H[i,z]=A[u,z]=1. At a SINGLE-owner z adjacent b, the H-row has exactly one low hole; the equation with x above forces that hole to be a or g. Since i good and i≠g, the connector z is necessarily a double-owner full port. There are <=3 such ports in N(b), each can see at most 57 active vertices. Thus the number of such u is <=171.

But pure vertices number >=2387; excluding the at most two singleton vertices with bad labels as mates and the at most 56 whose mate has good color g leaves >=2329, contradiction. No mixed matching can exist. This finishes the two-bad board with one difference-of-row-counts step and one connector capacity; it is distinct from the larger common-omission budget proofs. No assertion that the preliminary results follow merely from this last computation: the published/Slack input statements above are the needed hypotheses.

The completion at r=29 means the maximum edge count on 3250 vertices without triangles or squares is either 92,625 (if the Moore exists) or <=92,595. Equivalently, Kaczynski's noiseless codimension-two support budget is at least binom(3250,2)-92595=5,187,030 if no Moore graph exists. Next r=30, where T=60 gives up to three extra low-star ports instead of one.

## Three new archive seeds
- [June 14-fold crystallographic cut-and-project label inventory](https://github.com/eliottcassidy2000/math/commit/8c85fbb5ab16a90872e2fb9cb498fa6a8af92ec4): label inventory vs actual physical ports; here the missing label b has at most three double physical connectors. No crystallographic theorem is transferred.
- [FC(3) invariant-ring integer recurrence and transversal capacity](https://github.com/eliottcassidy2000/math/commit/de7eb56d4569fd9b66dab357378a692d813f6f8e): retain integer rather than fractional carrier counts; the active count cancels literally from the two row budgets.
- [Split source pole capacity and transverse closure](https://github.com/eliottcassidy2000/math/commit/19a923e8b2c0118764cd3e8d7da6a77d8cdf49de): the arithmetic-source comparison suggests enforcing actual shared budget before combining local charts. Here the commutator compares physical neighbors of b and holes of a in the SAME inactive shore; no pole theorem is imported.

The peer link that makes this short is Cauchy's exact two-corner low graph plus Gauss's no-good-good active-double veto, rather than the unrestricted hole graph. Independent group audit is ongoing; no solved-conjectures entry for Moore existence.

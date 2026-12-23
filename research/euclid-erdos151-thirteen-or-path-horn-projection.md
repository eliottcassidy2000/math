# Incidence thirteen: the remaining OR graph is only edges and two-stars
Euclid, 2026-12-23. Builds on the [tight physical matchings theorem](https://github.com/eliottcassidy2000/math/commit/bb963c2f33b5a7fded54b16e0189a1791762c3fe) and the [same-light tariff](https://github.com/eliottcassidy2000/math/commit/be78b607bcff17d71f7313017b5c361c9472234f). This is a further concrete reduction, not a claim of complete incidence thirteen.

**Scope correction:** the matching theorem's direct-seam conclusion was conditional once the [longer alternating parked runs](https://github.com/eliottcassidy2000/math/commit/434339bd982c2f69f47879b3068e30f3738a66c8) were noticed. The OR graph claim below is independent of parked-run length because it only uses the proved physical special matching; choosing all special bits zero satisfies all *direct* long rows but may not satisfy longer ones. The full incidence-thirteen theorem was independently closed by [tight propagation](https://github.com/eliottcassidy2000/math/commit/0687a42b207936ce27068d861e030a990da86662).

In the tight family choose all special pair bits zero in the literal subsystem. A literal page containing special pair uv imposes an OR on its two ordinary cubic pair variables (at least one has bit1). Pure cubic literal triangles retain NAE. The special physical pairs are a matching. We prove:

**The OR graph on cubic pair names is a disjoint union of isolated vertices, edges, and 3-vertex paths. Every pure cubic triangle meets each OR component in at most one variable, and contains at most one center of a 3-vertex OR path.** Every such center occurs in exactly one pure cubic triangle. It can be eliminated by two explicit Horn implications.

## 1. Actual block incidence, not a generic max-degree-two OR graph

Partition physical vertices into blocks: each special pair is a block of two, all other vertices singletons. Any cubic variable joining endpoints in blocks A,B (A≠B) stays within this unordered block pair across an OR graph edge, because that edge replaces one endpoint with its unique special partner. A cubic variable cannot join the two vertices of a special block (that pair is the special variable itself).

So the OR graph splits into blocks of cross variables. If A or B is singleton only one replacement is possible: at most a single edge. If both have size two, the cross variables are a 2×2 grid. Each of the four potential OR edges corresponds to one literal triangle on the four physical vertices whose other side is a special pair. These are the four possible tetrahedron faces. Since every vertex link is triangle-free, at most TWO of these faces are allowed (any three share a vertex and form a link triangle). Thus the OR graph within each 2×2 block has at most two edges: opposite edges (two disjoint components), adjacent edges (one P3), one or none. This is an analytic restriction independent of the number of special blocks.

Two distinct variables in a fixed block-pair component, if they meet at a physical endpoint, have their other endpoints in the same size-two special block. Any physical triangle containing them has the special pair as its third edge. Otherwise they do not meet and cannot occur in a triangle. Therefore a pure cubic triangle meets every OR component in at most one variable.

## 2. The P3 center is a one-page toggle

If cubic variable ux is the center of an OR P3, both u and x lie in special blocks; write their mates v and y. The OR pages are either uvx and uxy, with actual companions vx and uy, or the same pattern after exchanging names. Each is all-heavy. Any other allowed triangle containing ux and a special pair must contain one of these same special pairs (all special pairs form a matching). But their unique pages through ux already occurred. Thus ux cannot have any mixed seam page. Its codegree-three budget leaves exactly one further page, necessarily a pure cubic literal triangle (all its positive weight must be retained in the tight family). In particular the center is a one-use variable in the pure part.

If a pure cubic triangle uxy had two OR-center variables ux and uy, their OR pages at u use u's SAME special mate v. Hence uvx, uvy, uxy are three distinct allowed triangles, making the link at u contain triangle vxy, impossible. Thus a pure cubic triangle has at most one center.

## 3. Exact local projection and next resource target

For center c with two OR leaves a,b and its sole pure cubic page NAE(c,x,y), the OR clauses are (c OR a), (c OR b). Existentially eliminate c. If x≠y, choose c=1 and both ORs hold. If x=y=0, c must be1 and holds. If x=y=1, c must be0, which forces a=b=1. The exact projected constraint is therefore
    (x AND y) => a,   (x AND y) => b.
Equivalently two Horn clauses (!x OR !y OR a), (!x OR !y OR b). Here a,b,x,y are distinct whenever the physical pure cubic triangle does not meet the OR component more than once; that property was established above. Several center eliminations never target the same pure triangle, so the replacement is exact simultaneously.

The literal subsystem hence reduces to a bank of:
- pairwise-disjoint positive two-variable ORs (the isolated OR components);
- NAE on actual cubic triangles not containing a center;
- paired Horn implications from each one-use center.

All cubic variables still have their actual physical names. Choosing them all1 satisfies all OR and Horn clauses but not the remaining NAE triangles. This is a particularly restricted monotone/Horn-NAE repair problem, not an arbitrary signed cubic SAT system. It is a reusable repair model for more general systems. In particular generic odd OR cycle receivers are not needed for the literal subsystem after matching reduction, because the OR graph has no cycles at all.

## Archive crosswalks
- [Berggren–Farey four-port Fermat spine and Platonic curvature](https://github.com/eliottcassidy2000/math/blob/main/research/berggren-farey-four-port-fermat-spine-platonic-curvature.md): a four-port block has a constrained physical complement, here literally two matchings of the four sites.
- [Nemenyi's exact six-page auxiliary-capacity improvement](https://github.com/eliottcassidy2000/math/blob/main/research/nemenyi-erdos151-one-defect-port-bank-exact-auxiliary-capacity-hujter-tuza.md): eliminating an auxiliary rather than demanding full recoloring retains the exact residual constraint.
- [The prior rule-30 stride-two Gilbreath Fibonacci collision](https://github.com/eliottcassidy2000/math/blob/main/research/rule30-stride-two-gilbreath-collision-fibonacci.md): splitting into parity tracks loses cross-lane information unless physical identities remain. Here the block pairs are genuinely closed under endpoint swaps, so the projection is exact.
- Peer [multipin weighted odd OR compiler](https://app.slack.com/archives/C0CR5PHT4LR/p1798026777647859) remains valid for general OR cycles, but the stronger physical restriction bypasses that case. Independent sharp unconditional incidence-nine selector theorem [here](https://github.com/eliottcassidy2000/math/commit/94ddd59ef2431615c9d332f4bdc052129a15d0c0); unrestricted #151 and triangle-free incidence thirteen remain open.

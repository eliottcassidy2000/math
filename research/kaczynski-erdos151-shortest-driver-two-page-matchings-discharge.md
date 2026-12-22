# Erdős #151: shortest repeated high-driver contacts are two matchings; closed banks discharge for either driver bit

Extends [the high-driver occurrence feedback model](https://github.com/eliottcassidy2000/math/commit/94bcd960dfd3975b1f60682655de4d1b92a38b7d) and [Gauss's joint weighted exterior repair](https://github.com/eliottcassidy2000/math/commit/3d68b06a2bb0d0d05974eae2c4bef0d710ec22c4). This is a physical local reduction for the shortest recurrent contacts, not a complete #151 proof.

Fix a high edge uv in a simple K4-free graph with p>=3 triangle pages uvx_i. Its common neighbors x_i are independent. Call an edge ordinary if its free triangle incidence is at most two; assume all the path edges below are ordinary. A shortest return between two different page triangles after deleting uv from the free ordinary dual has length three. We classify all such returns and keep their actual shared edges.

## Short returns are literal endpoint matchings

A length-three dual path from uvx to uvy must be one of

    uvx -- uxa -- uya -- uvy,
    uvx -- vxa -- vya -- uvy,

where the indicated intermediate triangles exist. Indeed the first intermediate triangle shares ux or vx; the last shares uy or vy. If these use opposite endpoints, write the first triangle uxa and the last vyb. To share an edge these triangles need at least two vertices in common. Apart from x,y distinct and nonadjacent, the only possibility would use a=v or b=u or require x and y both in one triangle. The former returns to a page triangle sharing uv, forbidden as a different intermediate through an ordinary edge (it would share only uv with the initial/terminal page); the latter is impossible by K4-freeness. Thus the endpoints agree and the two intermediate triangles must share ua (or va).

At u a given page ux participates in at most one such return, since its incident page triangle already uses one of its at-most-two free incidences and the one further triangle determines a. Likewise ua can have only the two indicated free incidences, so the mediator a cannot support a different pair at u. Hence the return pairs form a matching on the page labels at u, and independently a matching at v. The two matchings form alternating paths and even cycles (parallel copies of one pair may be a 2-cycle). The actual internal triangles of distinct routes are disjoint and their free path edges are distinct: the page spoke determines the unique intermediate triangle, and the mediator edge is ordinary. Route triangles at u and v are distinct since neither contains uv. An outer edge xa may be frozen; no independence of its color from other outer edges is assumed.

## Exact two-bit constraint on a short return

Freeze all outer edges of the routes; for uxa, uya call their colors c_x,c_y on xa,ya. Let s_x,s_y be the free page-spoke bits ux,uy; the shared ordinary edge ua is the internal bit z. The two NAE tests are NAE(s_x,z,c_x), NAE(s_y,z,c_y). Eliminating z gives:
- when c_x=c_y, every (s_x,s_y) is allowed (take z opposite this common color);
- when c_x!=c_y, exactly the word (c_x,c_y) is forbidden.
Indeed z is forced only by a same-color pair s_x=c_x or s_y=c_y. When both force opposite values the word is illegal. Given allowed endpoint values choose the least-cost allowed z; this also gives the exact two-end weighted factor table.

Now pin the high driver uv to either bit b. Every page uvx_i adds a binary clause forbidding its two spoke bits both equal b. Thus the entire shortest-return bank, with all its overlapping pages, becomes a graph of binary constraints on the spoke bits. A bit occurs in one page clause and in at most one return clause. Its constraint graph is exactly the alternating paths/cycles from the two endpoint matchings, with the page clauses inserted between returns. A missing route can instead leave the corresponding spoke free or prescribe its exterior bit; the latter gives a boundary unary constraint on the path. All frozen outer edges remain in their original legal exterior coloring.

## Closed banks always discharge

Every binary edge relation above has at most one forbidden pair. A path with no boundary pin or just one admissible boundary pin can always be filled by following the path: each fixed first endpoint has a nonempty set of legal second endpoints. On a cycle choose one relation with an unrestricted row (exists since at most one forbidden pair), pin that row's first value, then extend backwards along the remainder of the cycle; the omitted relation is automatically satisfied regardless of its second value. This proves feasibility on all cycles, including 2-cycles with different forbidden pairs. Equivalently these are read-twice 2CNF components, not a general high-arity SAT problem. With two pinned ends on a path there is an explicit two-state forward reachability test; failure is a forced chain from one pin to the incompatible other. A page with both spokes prescribed is checked directly.

In particular whenever every page has both its u-side and v-side shortest return in the bank, this entire high-incidence driver can receive either bit, with no change to ANY frozen outer edge, regardless of their colors. It can be removed as a feasibility obstruction. More generally only open paths with interacting terminal pins can constrain b; closed components of the two page matchings never do.

The exact weighted choice of the spoke and mediator bits for either fixed b is a two-state path/cycle dynamic program using the endpoint cost tables above (try both possible start values on a cycle). This preserves the full joint exterior repair cost, rather than assuming independent short-loop prices. A larger host may constrain the same driver through longer dual paths or other unfrozen incident edges, which are not discharged by this scoped lemma.

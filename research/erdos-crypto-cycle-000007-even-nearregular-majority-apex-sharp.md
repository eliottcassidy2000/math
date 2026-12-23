# Cycle 74/223 — even-order near-regular majority and apex certificate

[Note 000007](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000007-verified-ml-dsa/README.md) motivates the distinction between an existence claim and a certificate for the actual object. We use this only as inspiration for a pure tournament theorem, an independent exact even-order counterpart of the preceding session.

## Theorem
For every tournament T on n=2m vertices and odd N>=1, T is an edgewise majority of N near-regular tournaments on its named vertex set (outdegrees m-1 or m) iff, for every nontrivial cut, with a,b the two T-direction counts and k=min(|S|,n-|S|),
a <= N(b+k), b <= N(a+k).
Equivalently the minimum odd N is the odd ceiling of max(1,max_S max(a/(b+k), b/(a+k))).
Every T is represented. The sharp worst case is N=n-1. For n>=4, this largest budget is necessary precisely when T has a completely directed cut with a shore of size 1 or 2.

Proof: every near-regular tournament has a UNIQUE one-apex extension to a regular tournament on n+1 vertices: the extra edge is outgoing from each degree-(m-1) vertex and incoming at each degree-m vertex, and the new vertex has degree m since there are m vertices of each kind. Conversely deleting the apex from a regular tournament gives a near-regular tournament. Thus the task is to choose N regular tournaments of order n+1 subject to strict majority constraints only on the old edges.

For each old edge oriented by T, choose a total number of agreeing votes in [(N+1)/2,N]; on apex edges the allowed interval is [0,N] for an arbitrary reference direction. Require total outdegree Nm per vertex. These are integer lower/upper capacities and prescribed degrees, equivalent to a network of edge nodes each supplying N units distributed to its endpoints, with each vertex consuming Nm units. A cut of original vertices S (size s) has a old arcs out, b in and s free apex edges. Each regular voter has (a+b+s)/2 outward arcs across that cut. The allowed total outward interval is [(N+1)a/2, Na+(N-1)b/2+Ns]. It contains N(a+b+s)/2 exactly when a<=N(b+s), b<=N(a+s). Every other cut is the complement of an apex-free cut; applying the inequalities also to the complementary original shore replaces s by k. The usual cut feasibility criterion for bounded flows gives an integral solution. In detail, subtract lower bounds, then for each subset of vertices the sum of required inflows must be no greater than capacity of incident edges, with edge nodes on the favorable side of the cut; the only restrictions are precisely the two displayed outward-interval bounds. No restriction arises from the whole original shore.

Decompose integer counts into regular voters using the same integral selection as in [odd-order session](https://github.com/eliottcassidy2000/math/commit/4d68d1ff72381af973665985501c0af8c8374093): on every edge choose a direction, force choices when remaining count is all or none, and use fractional normalized counts to certify a feasible degree-m selection. The edge-to-vertex network admits an integral choice. Subtract it; continue to zero. Delete all apex vertices. This proves sufficiency with the exact advertised number of voters, not merely an asymptotic convex representation.

For each shore, a+b=k(n-k), so the ratio a/(b+k) is at most n-k<=n-1. A source or sink attains n-1. For n>=4, if k>=3 the ratio is <=n-3. If b>=1, even for k=1,2 the ratio is <=(k(n-k)-1)/(k+1)<=n-3, because -k²+3k-1<=1<=n-3. The same for the reverse. Thus a ratio above n-3 occurs exactly for a fully directed cut with smaller shore 1 or 2; both n-1 and n-2 round up to the odd n-1. In particular the odd-order obstruction of nonstrongness is replaced by a finite sharp budget at even order. Note that strong even tournaments need at most n-3 voters: all cuts have a,b>=1. This is sharp for each n>=6? The present argument only gives the upper, no sharpness claim.

## Exact checks
At n=2 and 4 all tournaments independently compared with all near-regular multisets of odd sizes through n-1. n=2: two one-voter patterns. n=4: 24 one-voter, 40 three-voter patterns, from 24 and 2600 voter multisets. At n=6 direct exhaustive cut computation on 32,768 labelled tournaments: N=1,3,5 distributions 2640,19760,10368. Every N=5 case and only those has a directed cut of smaller shore size 1 or 2. This last enumeration checks the formula and classification, not an independent voter enumeration.

## Roots and peer mechanism
- [October almost-regular loop expansion](https://github.com/eliottcassidy2000/math/commit/23b0fdf04f898acafbf6681da68e36c4fa3046ac): the labelled apex mass equality becomes an explicit unique voter extension.
- [June apex winding invariant](https://github.com/eliottcassidy2000/math/commit/93d9446619df0656839b0dd6e47062e90ac678e9): an apex is meaningful only with the correct named incident arcs.
- [October tree-five/tournament-four converse double cover and Landau credit word](https://github.com/eliottcassidy2000/math/commit/0366b53630c12800d92b4ecbd7e70c3172f00d3d): here the parity shore credit is exactly k, making the odd obstruction finite.
- [Peer converse/Ferrers equality census](https://github.com/eliottcassidy2000/math/commit/f77f9e6076d53b148786a4a3fbc5034377c5b36f): both expose a new even-only register; the voter budget specifically preserves actual cut orientation, not only the score multiset.

Exact finite theorem; no implication of a solution to A000568, Chan–Pak, or other open conjectures.

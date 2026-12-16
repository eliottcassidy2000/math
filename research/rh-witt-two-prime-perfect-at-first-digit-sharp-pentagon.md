# Two-prime Witt rails are perfect at the first digit, but not at the second

This extends the [three-prime pentagon obstruction](https://github.com/eliottcassidy2000/math/blob/604e440293c39848ea2d3c8d8464f03d27221b39/research/littlewood-rh-witt-rail-local-global-chromatic-obstruction.md). On any finite selection of taps at a common cutoff D, one shared color is required to avoid every selected local conflict. At precision one, a conflict means degree sum ≤D and a shared selected prime divisor.

## Two primes: exact constructive coloring on every induced bank

A light tap has degree ≤D/2; heavy taps are independent. Ignore light taps divisible by neither prime (isolates). Sort the light taps of type p-only and q-only separately by degree, and give the j-th tap in each list the same color j. Give the light taps divisible by both private colors distinct from these. This is proper on the lights: the only shared colors are across the disjoint types.

Moreover **every degree prefix of lights** is colored optimally by that one assignment. If its type counts are A,B,C, it uses C+max(A,B) colors. A clique of that size takes all C plus the larger single-prime type. For a heavy tap x divisible by both primes, its neighbors are exactly the active lights through D−x; it needs one color beyond the clique count of that prefix, or any available color absent from it. If x is divisible by just one prime, its neighbors are a clique with distinct colors. If divisible by neither it is isolated. All heavy taps can independently take a missing color from a palette of size equal to the largest of these lower bounds and the total-light clique count. Thus the construction attains ω exactly, for every selected bank and every induced sub-bank. This is stronger than ruling out the original C5 alone. It gives a sorting algorithm, with binary searches for neighbor counts and a first-unused-color read. In particular it does not require the unrestricted palette to be compatible with extra named lists.

Checked against explicit clique enumeration in 40,960 finite tests (all four membership assignments per tap for six taps of degrees 1,...,6, cutoff 4,...,13); arbitrary abstract membership only makes this check more general. The exact rule resembles the [consecutive-prefix accounting in the single-prime rail count](https://github.com/eliottcassidy2000/math/blob/276c1f1b7cc346bc22532cf58ba99aeac6c10a2e/research/rh-witt-rail-count-closed-form-and-direct-coloring.md), but here the required matching is across two different prime labels. In the [shared Project 07 frame](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0e06bad7d670b27f8c956e7ff642d130780b53e8/sources/project07-common-translation-three-comparison-obstruction.md) an analogous issue is whether one actual choice can serve both local charts.

## One extra dyadic digit is enough to break it

At p=2 with precision 2 and p=3 with precision 1, cutoff **15** gives this chordless pentagon:
  2 — 4 — 6 — 3 — 12 — 2.
The consecutive prime labels are 2,2,3,3,2. At the dyadic place alone there is a four-vertex path; at the ternary place alone there is a three-vertex path. Each needs two colors, their union needs three. The dyadic path can occur precisely because a dyadic precision-2 graph need not be a threshold graph on its full set of active taps.

15 is the first cutoff for this prime/precision pair. Below 15 the only possible ternary edges are 3–6 and 3–9. The odd taps 3,9 have no dyadic edges and 9 is a leaf; deleting it leaves 3 at most a leaf. Thus no cycle can use any ternary edge, and the [single-place graph is perfect](https://github.com/eliottcassidy2000/math/blob/6e53db5d9e95566a7a1acb5593bec7a85eefe40d/research/rh-witt-carry-conflict-graph-perfect-and-exact-rails.md).

If both precisions must equal 2, cutoff **22** gives the pentagon 3—9—6—4—18—3 (prime labels 3,3,2,2,3), and its minimality at these two primes was exhaustively checked. To reproduce the scan for every D≤22, enumerate all 5-subsets of positive taps ≤D divisible by either prime, compute their ten edge predicates, and test for all five degrees being 2 (a simple graph on five vertices with every degree 2 must be C5). The same method gives first cutoff 21 for k₂=1,k₃=2.

This is about finite physical sharing. No conclusion about an RH estimate follows from either the two-prime constructive theorem or its second-digit failure.

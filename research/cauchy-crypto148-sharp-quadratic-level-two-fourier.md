# Exact degree-two Fourier L1 extremum via affine graphic support

Crypto rotation 000148 (189/223). Read [pinned source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000148-forrelation-not-in-ac0p) and the opening tex/exact.tex on level-two sums and idempotent ranks. The paper treats arbitrary polynomial degrees and all primes. Here solve only the exact binary quadratic case, independent of input length. No general Forrelation or PH result is claimed.

For a real sign function f(x)=(-1)^q(x) where q is a Boolean quadratic polynomial over F_2, write Fourier coefficients with normalized uniform averaging and set L2_1(f)=sum_{i<j}|fhat(e_i+e_j)|.

## Sharp universal constant

For all n and all binary quadratic q,

    L2_1(f) <= 21/8,

and equality holds precisely when the polar rank is six and the Fourier support is the even-weight vector space on seven named coordinates (all other coordinates zero). For 0/1 quadratic Boolean function q, its nonconstant Fourier coefficients are -1/2 those of f, so its sharp level-two bound is 21/16.

Proof: let the polar alternating form have rank d=2r. Its Walsh support is an affine coset A of dimension d, and every nonzero coefficient has magnitude 2^(-r). To see this, squared unnormalized Walsh sum reduces after changing variables to a sum over differences; a nonradical difference cancels, while the radical sum is either zero or its full size depending on a linear character. The nonzero locations are exactly the affine solutions of those radical constraints. Conversely any affine coset of any even-dimensional vector space arises by choosing the polar radical to be its direction's orthogonal complement, equipping the quotient with a nondegenerate alternating form, taking a quadratic refinement and adding a linear form to place the support.

It remains to ask how many weight-two vectors may lie in A. Make a simple graph G with those vectors as edge incidence columns. Discard isolated vertices. If G has v active vertices and c connected components, its incidence rank is w=v-c (each component has even-sum image). Augment each edge column with a final coordinate 1. The rank rises by zero if G is bipartite, by one otherwise: the all-one edge row is in the incidence row span precisely when vertex labels assign different binary colors to adjacent vertices. The affine hull dimension of these edge points is augmented rank minus one. Therefore

* If G is not bipartite, w<=d. With component sizes v_i and w_i=v_i-1, its edge count is at most sum binom(w_i+1,2)<=binom(d+1,2). Equality forces one component, the complete graph on d+1 vertices.
* If G is bipartite, w<=d+1. The edge count is at most sum floor((w_i+1)^2/4)<=floor((d+2)^2/4). The last inequality follows from superadditivity for integers w_i>=1 (successive differences of floor((w+1)^2/4) are nondecreasing and start at 1). Equality is attainable by a balanced bipartite graph of d+2 vertices, whenever that many coordinates exist.

For d=0 the bound on the count is 1; d=2 the bound is 4; for all even d>=4 the clique expression strictly exceeds the bipartite expression. These give level-two maxima at each polar rank: 1,2,10/4,21/8,36/16,..., zero-adjusted if not enough coordinates. After r=3 the sequence r(2r+1)/2^r strictly decreases: its successive ratio (r+1)(2r+3)/(2r(2r+1)) is below one for r>=3. Thus the global equality graph is K7, whose incidence image is even-weight space on its seven vertices, exactly dimension six. Its affine hull is already linear (contains 0 because a triangle's three edge columns sum to zero), so A equals that image. Such a support can be realized by the previous converse. In particular the equality function depends on only these seven coordinates, and is invariant under simultaneously flipping them.

## Finite length and verification

For even d<=n-2 both graph constructions are available, so the rank-specific weight-two count maximum is exactly the larger of the two formulas (including d=0). For n odd, d=n-1, the clique on all n coordinates is optimal (also at n=3). For d=n even, the entire support is the full cube and the count is binom(n,2). Consequently sign-function maxima for n=1,2,3,4,5,6 and n>=7 are respectively 0,1,3/2,2,5/2,5/2,21/8.

Replay by enumerating all subspaces in dimensions 1..6 via adjoining an outside vector, deduplicating sorted spans; for each even-dimensional span enumerate distinct affine cosets and count weight-two elements. All 14,605 cosets checked and maxima match. The argument covers all n, including the K7 family beyond the replay.

## Archive crosswalk

* [June S34 QR Fourier correlation constant and 7-threshold](https://github.com/eliottcassidy2000/math/commit/da6de73980bfdefe5a10b5c97e1d95164d544ca4) studies cancellation by residue shells. Here the 7 threshold comes from the rank-six affine graphic capacity, not a quadratic-residue coincidence: the spectral magnitudes are flat and only the support can win.
* [Binary Petersen trap quadratics](https://github.com/eliottcassidy2000/math/commit/74c920b2f1801d693a867241c47e8c8acf561946) encodes a six-return trap by five quadratic relations. The present result bounds each individual quadratic sign's level-two variation; their joint indicator is a product and may have higher degree, so a common trap bound needs additional information.
* [Tournament transitivity Fourier matching support](https://github.com/eliottcassidy2000/abstract-structures/commit/5cb97fb98e3386dafa44ca17465596704214a843) uses maximum matchings for top-degree support. The low-degree quadratic extremum here instead uses a complete graph and an affine incidence-space argument, giving a sharp complement to that high-degree geometry.
* [Peer two-mark Hamming affine/projective charts](https://github.com/eliottcassidy2000/math/commit/77cc48ba8a60644693c5a81cbc91fd8505d64f4e) recovers coordinate incidence from joint pair observations. Similarly the current proof reconstructs the support's affine dimension from its physical two-coordinate edges, with the extra bipartite row detecting affine rather than linear concentration.

The distinction between signed effects and their absolute sum is exact at quadratic degree. A route to higher-degree results would have to control nonflat Fourier amplitudes and supports not lying in one affine coset; the rank-six extremizer does not extend automatically.

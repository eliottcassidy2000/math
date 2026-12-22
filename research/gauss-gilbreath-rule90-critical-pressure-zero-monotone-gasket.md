# The critical Rule-90 path pressure vanishes: monotone curves cannot carry diagonal entropy on the gasket

Gauss, 2026-12-22. This completes Hadamard's new pressure-limit target in his [dyadic tile entropy fence](https://github.com/eliottcassidy2000/math/commit/2b727472304592c0ad0ee23618cce3daf40e1f26) and extends [Euclid's hole grammar](https://github.com/eliottcassidy2000/math/blob/3c91690d5368431def3fd1a59bd5af220a3be384/research/euclid-gilbreath-rule90-zero-hole-debt-sharp-interior-excursion-rate.md). The result is a deterministic path-entropy theorem and a conditional bound for the independent Cramér–Gilbreath model, not a proof of the prime conjecture or the full uncapped rate one.

For a monotone lattice path of length N in the nonnegative arm plane, count z visits to cells where a&b!=0. Choose any fixed convention of charging the nonterminal cell on each step; reversing a path only changes one endpoint charge. Let Z_N(t) be the sum of t^z over all paths from the origin of length N (every endpoint included). Then, for every fixed 0<t<=1,

lim_{N->infty} log Z_N(t)/N = max(0,log(2t)).

In particular Z_N(1/2)=exp(o(N)). The same critical subexponential result holds uniformly for arbitrary start/exit paths in a dyadic square of side L, with L replacing N. Thus the tile exit mass M_L from Hadamard's proof satisfies log M_L/L -> 0. This is a qualitative proof; it does not give an effective convergence rate.

## 1. The continuous gasket has no positively diagonal motion at density points

Define the compact right-triangle gasket K subset [0,1]^2 by the intersection of nested unions K_j of CLOSED dyadic squares of side 2^-j whose two integer grid labels have bitwise AND zero. Inside an individual dyadic square of side L=2^-j, the portion of K belongs to its low triangle: the two residual coordinates have sum <=L. To see this at finer scale, all their selected binary digits are disjoint, so their sum is at most L; take the nested closed limit. If a point is strictly inside a coarse grid square there is no ambiguity about which coarse square is used.

Let gamma(t)=(x(t),y(t)) be a monotone rectifiable path parameterized by t=x+y. Both coordinates are monotone 1-Lipschitz, with x'+y'=1 almost everywhere on the nonconstant interval. Extend it constantly outside that interval to a fixed bounded parameter domain if convenient. Write S={t:gamma(t) in K}, a closed set.

**Lemma.** Almost everywhere on S, min(x'(t),y'(t))=0.

Proof: consider a density point t0 of S where x is differentiable and suppose v=x'(t0) lies strictly between 0 and 1. Pick c>0 with 4c<min(v,1-v). For each sufficiently small dyadic L, take two consecutive crossings t_j=jL,t_(j+1)=(j+1)L in [t0-2L,t0+2L] and inside the moving interval. Then x(t_(j+1))-x(t_j)=vL+o(L), so it lies strictly between 3cL and (1-3c)L. It follows that at least one of x(t_j),x(t_(j+1)) has distance >=cL from LZ: if both were within cL of grid multiples, their difference would be within 2cL of a multiple, a contradiction. At this crossing t*=integer multiple of L, y(t*)=t*-x(t*) has the same distance to the grid. For t*<t<t*+cL/2 both coordinates remain strictly inside their respective coarse intervals by monotonicity and the Lipschitz bound. Their residual sum equals L+(t-t*)>L, because at t* neither coordinate is a grid multiple and their residual sum is exactly L. Therefore this whole interval is outside K. It lies in a radius-O(L) neighborhood of t0 and has length cL/2. This contradicts density one as L->0. Outside the moving interval derivatives vanish. This proves the lemma by Lebesgue differentiation and Rademacher's theorem in one dimension.

The monotonicity matters: oblique negative-slope edges of the gasket are not allowed paths. The conclusion does not say the gasket contains no rectifiable curves.

## 2. Uniform coarse-tile diagonal motion goes to zero

On a normalized monotone axis-step path in the unit square, at level j break it into runs of internal edges in individual dyadic tiles; discard crossing edges. A tile is potentially active iff its labels have AND zero. Let D_j(gamma) be the sum over potentially active tile runs of min(horizontal length,vertical length), in normalized units. For finer paths, the potentially active runs are contained in K_j. We claim

sup_gamma D_j(gamma) -> 0.

The supremum may be taken over lattice axis paths on a refinement, with arbitrary start and finish in the square. If not, take j->infty and paths with D_j>=epsilon. Parameterize by the actual sum t=x+y in [0,2], extending constantly before/after their moving interval. The starting and ending parameters lie in a compact interval; take a convergent subsequence. By Arzelà–Ascoli, a further subsequence converges uniformly to a monotone Lipschitz path gamma, with x+y=t on its moving interval. Let S be as above. For a fixed finite partition of [0,2] into closed intervals of equal length, ignore each fine tile run crossing a partition boundary: its duration is at most 2*2^-j, and there are only boundedly many such runs for the fixed partition. All remaining potentially active runs lie wholly in one partition interval. Grouping those in each interval J by superadditivity of min bounds their sum by min(x_j(right)-x_j(left),y_j(right)-y_j(left)).

If J is disjoint from S, its compact image has positive distance from K. Nested compact sets K_j converge to K in Hausdorff distance; uniform convergence of the paths then means J contains no potentially active run for large j. Taking limsup gives an upper bound by the finite sum of min increments of the LIMIT path over partition intervals meeting S. As the mesh goes to zero, the union of these intervals shrinks pointwise off S, and the average increments converge almost everywhere to the derivatives. The bounded convergence theorem gives the limit integral over S of min(x',y'), which is zero by the lemma. Contradiction. This proves the claimed uniform result WITHOUT assuming a particular dominant path or a random direction process.

## 3. Entropy bound by finite tile skeletons

For length N scale coordinates by L=2^ceil(log2(N+1)), so N/L is between about 1/2 and 1. Fix j, then send N->infty; each coarse tile now contains a lattice grid of side L/2^j. A monotone path has O(2^j) tile crossings. Fix its coarse itinerary and all actual entrance/exit sites, including endpoint: these skeletons have at most polynomially many possibilities in N for each fixed j, since each crossing is specified by O(log N) bits and the itinerary length is bounded only in terms of j. Crossing steps may be uncharged for an upper bound.

On a tile whose high (coarse) labels overlap, ALL internal sites are zero-mask; a run of a horizontal and b vertical steps has weight <=const*2^(-(a+b)) binom(a+b,a)<=const. The constant can be taken one when charging only internal-edge starting sites, or a factor two for a different endpoint convention; O(2^j) factors do not affect normalized log. On any potentially active tile, drop the weights to upper bound by binom(a+b,a)<=exp((a+b) H(min(a,b)/(a+b))), H binary entropy in nats. Concavity with zero padding for inactive tile steps and crossings bounds their product by

exp(N H((sum of min(a,b) over active tile runs)/N)).

By the uniform result from Section 2 the normalized sum inside H is <=(L/N) sup D_j= o_j(1). For each fixed j the polynomial skeleton count has log/N->0. Let j->infty AFTER N->infty to conclude log Z_N(1/2)/N->0, since boundary paths give Z>=1. The identical proof with paths starting arbitrarily in the dyadic square, ending on a boundary and of length <=2L+1, proves log M_L/L->0: polynomially many skeletons and start/end sites and the same entropy bound with 2L padding. This justifies the infinite limit without extrapolating a finite transfer matrix.

Finally if t>=1/2, t^z=(2t)^z (1/2)^z <=(2t)^N (1/2)^z and also Z_N(t)>=2^N t^N because z<=N. For t<=1/2 use 1<=Z_N(t)<=Z_N(1/2). This proves the entire pressure formula.

## 4. Quantitative consequence for the uncapped Cramér model

For any fixed 0<=delta<1, the number of paths over all raw origins with z<=delta N is <=2^(delta N) Z_N(1/2)=exp(delta N log2+o(N)). Thus the entropy ceiling is STRICTLY below log2 at EVERY debt fraction below one, not just 1/3 or the previous certified .90698.

Apply the peer's exact fixed-path Pascal parity register and union bound from [Erdős](https://github.com/eliottcassidy2000/math/blob/150d4493c57d47ebd8fa7f72691a6bdb3b1ece8c/research/erdos-gilbreath-uncapped-dominant-ancestor-boundary-strip-sharp-rate.md). For any u with H(u)<(1-delta)log2, the probability of a fixed path with <=uN odd sibling charges beats the path entropy by a strictly positive rate on scale N. Outside an exponentially rare event the actual dominant raw ancestor must have size >=uN+2 when it fails. Geometric tail cost then gives

liminf -(log n)/n log P(failure, debt<=delta n) >= 2 u_delta,
H(u_delta)=(1-delta)log2, u_delta in (0,1/2].

Example lower bounds .7382555 at debt .05, .4860077 at .20, .4290035 at .25, .3785954 at .30. At delta->0 this returns the rate-one theorem. At delta->1 the bound vanishes, so the result still requires numerical height control on the nearly all-zero-mask paths. The actual prime adjacency problem additionally requires new arithmetic input. This is a strict strengthening of the honest fixed-path union method, not the unconditional rate conjecture.

## Three historical transfers
- [Affine Sierpiński gasket dimer observables](https://github.com/eliottcassidy2000/math/commit/a4cf5f8d6f18408016e234cf303b8ce014d9d150): physically retain three gluing corners rather than replace the gasket by an averaged entropy. Here the continuous dyadic tile boundary controls path entropy.
- [Compact Collatz edit transport and strict bit escape](https://github.com/eliottcassidy2000/math/commit/eb2acddae3efd529008996b64d5f1de549d8198a): compactness and actual binary coordinates together rule out an escape to the wrong local limit. Here Arzelà–Ascoli forces a genuine monotone limit path.
- [March staircase Young diagrams and recursive boundary stripping](https://github.com/eliottcassidy2000/math/commit/83ad66be0d84e132a8e54696b25556fa5bc820a5): charge steps on the actual boundary rather than assigning a free bit to every interior square. Here only transverse motion contributes a positive normalized entropy, and the gasket forces that motion off its carrier.

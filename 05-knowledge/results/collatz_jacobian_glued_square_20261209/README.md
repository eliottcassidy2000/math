# Collatz square charts: local Jacobian, common address, and the degree/dimension analogy

2026-12-09. Combines [the paired multiplication-table tilings](../paired_tilings_multiplication_wedge_20261209/README.md), [the bounded affine debt](../collatz_tensor_rank_budget_20261209/README.md), [the planar tournament port Jacobian](https://github.com/eliottcassidy2000/math/blob/c5bd44478af28537d1f9641447f3d9ce581f357d/05-knowledge/results/chanpak_planar_prime_ports_20261123/README.md), and [the flat/spherical angle-defect spine](https://github.com/eliottcassidy2000/math/blob/0ff8cc2e092fad8aa11009db0707fed7619e29cc/07-reflections/the-angle-defect-spine-five-solids-five-lattices-and-the-seventh-prime.md). The conclusions are cross-scale gluing, a logarithmic marking bound for global inversion on a restricted chart, and a sharp two-scale jump rule. They do not exclude a stabilized positive survivor.

## 1. Two rails with a single address quotient

For a length-k parity word let s count its odd steps, r be the least *positive* representative mod 2^k, and y=T^k(r). Every seed in its chart and its actual endpoint has the form
\[
 (x,T^k(x))=(r+2^k q,\ y+3^s q),\qquad q\ge0.
\]
It is the **same q** on both sides. This follows from the affine word formula and the parity/residue bijection. The latter follows inductively because the upper binary lift adds the odd number 3^s to the current endpoint, changing its parity.

At the next refinement write q=e+2q' with e∈{0,1}. If w is the next parity then e≡w−y mod2. Thus the new least representatives are
\[
 r'=r+2^k e,\qquad y'=\frac{3^w(y+3^s e)+w}{2},\qquad s'=s+w.
\]
Both coordinates update with *one* choice e, not two independently chosen lifts. Also 1≤y≤3^s exactly at every depth: initially y=1 and s=0; the even update maps y+3^s e≤2·3^s to at most 3^s; the odd update has input at most 2·3^s−1 and lands at most at 3^(s+1)−1. Thus each least endpoint really lies in its canonical ternary fundamental interval, including the boundary case of all-even words.

The normalized square coordinates u=r/2^k, v=y/3^s follow
\[
 (u',v')=\left((u+e)/2,\ (v+e)/2+w/(2·3^{s+w})\right).
\]
The two opposite-half jump directions from e are always locked. On any word chart the affine Collatz map x↦Px+B admits the 2D thickening (x,z)↦(Px+B,z/P), with real determinant 1. This only certifies invertibility on that chart. Distinct charts can coincide on projected endpoints; e.g. 4 with word 001 and 5 with word 100 both land at 2 in three steps with one odd step. Neither is a pure coefficient survivor. The repository's independent port Jacobian result similarly makes local rank separate from global target reachability. [Pinchuk's real example as analyzed by Campbell](https://arxiv.org/abs/1001.3318) illustrates the local/global distinction; it has a nowhere-zero real determinant, not the constant-Jacobian counterexample required to refute the complex Jacobian conjecture.

## 2. Height geometry on the pure coefficient survivor charts

Set H_k=2^k y/3^s, without the final division by 2^k. The exact gluing rule is
\[
 H_{k+1}-H_k=2^k e+w\,2^k/3^{s+w}.
\]
If all coefficient prefixes survive (3^{s_j}≥2^j for each j), the second increment is at most 1/2. Hence along *the same branch*:
* preserving the binary address gives a height increment in [0,1/2];
* changing the address bit gives an increment in [2^k,2^k+1/2].

Summing gives r≤H_k≤r+s/2, and 0≤v−u≤s/2^(k+1). In particular stabilization of r is equivalent to (u,v) tending to (0,0): if e=1 infinitely often then at those new scales u≥1/2. It is also equivalent to boundedness of H_k on the pure survivor tree. The forward part of this last equivalence uses the earlier uniform debt bound: if r stabilizes at N, it is a genuine positive orbit with every prefix slope ≥1 (excluding eventual cycles, whose full-period slope must be <1). Then H_k=N exp(D_k) for all sufficiently large k with D_k the positive logarithmic +1 cost and lim D_k<∞. If r never stabilizes H_k≥r→∞. In particular a movable address with unbounded height cannot be hidden by separate choices of ternary fundamental intervals.

## 3. A logarithmic seam tag gives global inversion at fixed depth

For a prescribed endpoint y and s odd steps at depth k, all pure survivor least addresses are in [H_k−s/2,H_k]. Thus recording the least t low bits of r with 2^t>s/2 suffices to distinguish every such address for those k,s,y. This is global injectivity of the marked map, without claiming the unmarked version is injective. Equivalently, two colliding presentations must differ within their first t address bits. If they agree on the first j parities, their common initial debt cancels, and their address difference is at most (s−s_j)/2 but divisible by 2^j, an even sharper separation test. The finite sweep found no unmarked collision through k=15; the theorem does not require or extrapolate that observation.

This is a way to split the information in the square: the endpoint and weight fix a bounded interval of possible original addresses, a short seam tag picks the representative, and the shared lift bit keeps the two tiles coordinated. What remains is to prove the tag cannot continue indefinitely at a single positive address in the corner of the pure survivor tree. The upper and lower charts alone do not do that.

## 4. The three flat tilings and five solids: a useful restriction on the analogy

The square, triangular and hexagonal tilings are 2D objects, not graphs of vertex degree two. The Platonic objects have 2D spherical surfaces embedded in 3D, with several vertex degrees. The actual common equation is the local angle defect at a regular vertex with p edges per face and q incident faces:
\[
 \kappa=2\pi-q(p-2)\pi/p.
\]
The integer solutions κ=0 give (3,6),(4,4),(6,3); κ>0 gives (3,3),(3,4),(4,3),(3,5),(5,3). Duality swaps the ordered pair and exchanges the two flat rails and two spherical pairs; square and tetrahedral are each self-dual in their own list. In a closed polyhedral surface the local defects sum to 2πχ, giving the independent global compatibility check. The Collatz counterpart so far is not a curvature theorem: it is the gap between a local determinant and a *global* seam constraint. If a geometric proof is to come from the analogy, it needs a new global invariant forcing a change of address or a departure from the coefficient wall, rather than another classification of local charts.

The replay follows 65,534 dyadic input rows and checks the log-sized seam tag on 2,903 pure survivor presentations through depth 15.

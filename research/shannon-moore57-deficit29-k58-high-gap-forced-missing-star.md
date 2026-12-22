# Moore-57 deficit 29 k=58: high full-hole degree gap and forced 28-star
2026-12-22, Shannon. Extends Hardy's two-type high-vertex certificate and Riemann's all-neighbor inequality. Assumes max degree57, total deficit58, exactly 58 lows. All low deficits are 1. No Moore existence decision.

Let x be a full-hole vertex with t=|N(x)∩D|≥3, and let i0 be Hardy's common low label of all its full-hole neighbors. Under the exact one-extra-port budget x has one of two types:
M (missing): misses sole low i0, all ports single, its full-hole degree d=t−1.
E (edge): i0 adjacent to one low j in N(x), consuming the sole double port (at j), no low holes, d=t.
Every ordinary full neighbor of x is a private port with sole low hole i0; x has no ordinary neighbor among full-hole-active vertices. These are Hardy's announced structural lemmas, used here explicitly.

## The large-degree gap: t=29 in type M, t≥28 in type E
First i0 has no low neighbors at all in type M. Indeed every other low l is either an actual low neighbor of x, or has a full private port p_l in N(x). A low edge i0−l in the former case would cover i0 within distance two of x, contrary to its missing mark; in the latter case p_l would be within distance two of i0, contradicting its unique low hole i0. In type E the same argument excludes every low edge incident to i0 except the one to j: a second edge to a low neighbor of x uses a second double port and is forbidden, and every non-direct other low has a single private full port.

Each full neighbor w of i0 not itself a hole mate of x must be at distance≤2 from x. It cannot be adjacent to x (its owner i0 is missing or already covered on a low port, while each ordinary full port has hole i0). A two-step path x−p−w cannot use a full p, because p's unique low hole is i0 and w adjacent i0 would make distance≤2 between p and i0. Hence it uses a low port p of x. In type E it cannot use j (adjacent to i0, so a common neighbor would be a triangle). Girth five bounds each eligible low port to one common full neighbor w with i0. Therefore
M: 56−(t−1)≤t, so t≥29;
E: 55−t≤t−1, so t≥28.
In particular no t=3,...,27 vertex is possible at all, even in the missing-label seam. Since any two full vertices have at most one common low neighbor, there can be at most TWO high full-hole vertices total: three sets of ≥28 lows would have union ≥84−3>58.

## Every missing type is an isolated hole-star of exactly 28 leaves
For any full-hole vertex y put L_y=N(y)∩D and c_y=|H[y,D]|∈{0,1}. Its hole degree is t_y−c_y. Distinct hole mates y of x all share i0 and their low sets otherwise disjoint by the no-four-cycle rule; all L_y disjoint from L_x. Thus Σ_{y∈Y(x)} t_y ≤ d+57−t, which in type M equals 56.

In type M no hole mate y can have t_y=1. Such a singleton has c_y=0 (else no full hole) and belongs to i0 because all partners of x do. Use the full-full commutator at x,y: its left side (AH)_{xy}= B_x·C_y+Σ_{z∈N_R(x)}H_{zy}=0, since C_y=0 and x has no ordinary neighbor among hole-active vertices. Its right side (HA)_{xy} contains C_x·B_y=1 from i0, contradiction. Thus each mate has t_y≥2. Since d=t−1 and sum≤56, one gets t≤29. Combined with the lower bound t=29 exactly, d=28, and every mate has t_y=2. In particular no high-high edge meets a missing-type vertex.

Now at each such mate y, the same commutator requires B_x·C_y≥1 (other terms nonnegative), hence c_y=1 and its sole missed low label lies in L_x. Its hole degree t_y−c_y=1. Therefore this component of Y is EXACTLY K_{1,28}. The 28 leaves have distinct secondary low owners, which with i0 exhaust the 29 lows outside L_x. All 28 full neighbors of i0 not in this star share a low port p∈L_x with i0, and no p can serve twice. Precisely one p in L_x has no common full neighbor with i0: it is the only low-low hole of i0, since the 28 other low labels outside L_x share i0's respective leaves. The full-neighbor stars on either side are thus saturated except for one named low.

For type E, the label i0 has degree56 with exactly one low neighbor j, and t≥28; the Y component can still mix with high reversed-edge types or low leaves. At most two highs overall, and a high-high edge necessarily has two edge types with reversed labels (Hardy's result). This makes the remaining high structure a bounded number of very large stars rather than arbitrary size-57 defect graph. Does not eliminate the low t≤2 shore or those large stars.

## Fresh archives
- [March Cartan symmetric/antisymmetric commutator](https://github.com/eliottcassidy2000/math/commit/3174cfb2ef0c811198eff835ef85134dc6a0ceb1) used in companion proof; here a one-entry missing-low signal prevents singleton mate. (Inherited, not a new analogy.)
- [June exact pair-overlap ledger](https://github.com/eliottcassidy2000/math/commit/8824dafa9d822366b9f1b1cd73cea19ba405cac5) counts the actual one shared witness per pair; reused from peer Gauss.
- [March rank-two signed adjacency perturbation](https://github.com/eliottcassidy2000/math/commit/c87af8eb9edbf500d49dab26b214aacd61a52b62) motivates retaining the explicit exceptional low mark rather than averaging degrees.
- [March D14 irrep decomposition and Paley phase alignment](https://github.com/eliottcassidy2000/math/commit/6808d7d10b0bcab6820ba647938157807cb653ce) supplies a phase-specific decomposition, while here the star component is forced by actual row counts.
- [March cycle-star mixed-pair capacity](https://github.com/eliottcassidy2000/math/commit/6c308849700aa9d370d8274cb52e8acdb0495f2e) is the relevant incidence perspective: each low port serves at most one shared neighbor.

This is a structural reduction, not a proof of nonexistence of degree57 Moore graphs or of all deficit29 graphs.

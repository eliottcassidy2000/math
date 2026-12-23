# Exact signed decagon frame: subtracting Moore pentagon overlaps

Ordered cycle 52/223, directory 000011, pinned manifest a9d52cd52f439085d5bcb306a8c318cd258878e9 (manifest only). Pure graph geometry. Extends all-length cyclic nonbacktracking tightness d0a2b1bcf8ab71eb24357c14bfb6d0e4482e8bf1 and the peer's signed pentagon tight frame d1fe779a2c6be4e5342bb2fc5fd091b89ef0ef18. Lagrange's earlier near/far decagon count correction 4707f8d953784abad766b5753ca97ee773db82d5 is the exact historical starting point; new here is the signed tensor correction, not merely a count.

## Exact theorem

For any Moore graph of degree d≥2, put N=d²+1, g=d(d−1)²/2 and let P be the orthogonal cycle-space projector. For the unoriented simple 10-cycles,

Σ_C c_C c_C^T = λ10 P,
λ10 = (d−2)(d−3)(d²+1)(d³−3d²+d−1).

In particular the coefficient is 0 for C5 and Petersen, 202000 for Hoffman–Singleton, and 1694033055000 for hypothetical Moore57. This proves isotropy of the first length where cyclically nonbacktracking walks cease to be simple. The number of simple decagons is g λ10/10.

## Pentagons through a two-edge path

Let c_C be signed pentagon vectors; choose an orientation for each undirected 2-path p=u-v-w and set F_p to the sum of the pentagon vectors through p, each oriented consistently with p. Exactly d−1 pentagons contain p: choose x∈N(u) excluding v; x and w are distinct nonadjacent and have one common neighbor y, giving u-v-w-y-x-u. Distinct pentagons share at most a path of length two, as in the cited archive: any pair of shared vertices forces its unique path of length ≤2 to be shared; the proper subsets of the pentagon closed under those paths consist of a vertex, edge, or two-edge path. Hence each pair through p has inner product +2 and
||F_p||²=5(d−1)+4 C(d−1,2)=(d−1)(2d+1).

We claim Σ_p F_pF_p^T = N(2d+1)P. For a divergence-free flow a, let B=i(a_uv), A the adjacency. The sum of circulation over pentagons through p is (d−1)(a_uv+a_vw) minus the sum of the a-flux of alternative three-edge paths u-x-y-w. The latter multiplied by i is (BA²+ABA+A²B)_uw. By A²=(d−1)I−A+J and BJ=JB=0, for nonadjacent u,w this derivative is (ABA−AB−BA)_uw. Therefore i(F_p·a) = [d(AB+BA)−ABA]_uw.

On adjacent u,w we have (AB+BA)_uw=0 (no triangles), and (ABA)_uw=B_uw. The second equality follows by splitting the length-three walks u-x-y-w into x=w and y=u, since otherwise a 4-cycle would arise; both separate sums vanish by divergence, and their intersection contributes −B_uw, which is subtracted. Diagonal entries of all these matrices vanish by antisymmetry. Thus over all p (one per unordered nonadjacent vertex pair),
Σ_p(F_p·a)² = ½ ||d(AB+BA)−ABA+B||_F².

The trace contractions from d0a2b1bcf8ab71eb24357c14bfb6d0e4482e8bf1 show every term in this Frobenius norm is scalar times ||a||², because all powers of A lie in span(I,A,J), BJ=JB=0, and tr B², tr(AB²), tr(ABAB) are 2||a||²,0,2||a||². Since gradients vanish, this is a tight frame. Taking trace using N C(d,2) unoriented paths and the norm computed above gives N(2d+1).

## Subtract every repeated length-ten walk, including its sign

Every nonsimple cyclically nonbacktracking ten-step walk consists of two pentagons joined at a shared vertex. The pair decomposition and cyclic word counts follow the archive 4707f8d953784abad766b5753ca97ee773db82d5: same pentagon twice, ten directed started walks; distinct pair sharing only vertex, forty; distinct pair with shared path, twenty (the orientations on that path must agree). We explicitly retain the differing signed tensors:
* doubled pentagon gives 40 c_C c_C^T;
* vertex-only pair gives 40(c_Cc_C^T+c_Dc_D^T) (cross terms cancel);
* shared nonempty path gives 20(c_C+εc_D)(c_C+εc_D)^T, ε aligns the common path.

For fixed pentagon let b0,b1,b2 count other pentagons meeting in path lengths 0,1,2. Every 2-path belongs to d−1 pentagons; every edge to (d−1)² (select its two alternative endpoint neighbors and their common neighbor); every vertex to C(d,2)(d−1)=g. Thus b2=5(d−2), b1=5(d−2)², b0=5(g−1)−2b1−3b2. These counts are independent of the pentagon.

Let X_j be the sum over unordered distinct pentagon pairs intersecting in path length j of ε(c_Cc_D^T+c_Dc_C^T), for j=1,2. Multiplying the pentagon frame Σ c_Cc_C^T=NP by itself gives (5N)P+X1+2X2=N²P, because the signed overlap length is j. The two-path frame gives (5N)P+X2=N(2d+1)P; each intersecting length-two pair shares precisely one two-edge path. Subtract to get
X1+X2=N(N−2d−1)P=Nd(d−2)P.

Thus the complete nonsimple walk tensor is scalar times P, with scalar
N[40(1+b0)+20(b1+b2)+20d(d−2)].
The all-walk tensor is tight by the magnetic trace theorem, so subtracting the nonsimple tensor and dividing by 20 (each simple decagon contributes twenty directed started walks) proves simple decagon tightness.

For the scalar, take trace of the simple tensor, or use the exact nonbacktracking count minus the number of nonsimple walks. There are gN/5 pentagons and per-pentagon allocations of 10+20b0+10(b1+b2) nonsimple walks. Write t10=tr(H^10)/(2g) from the recurrence in the magnetic theorem. Then

λ10=t10−N(1+2b0+b1+b2),
t10=d^7−8d^6+28d^5−57d^4+78d³−74d²+51d−25.
Combining the polynomial terms factors λ10 as stated.

## Exact replay

On Hoffman–Singleton, used its 50-site two 5×5 arrays, internal cycle increments 1 and2 and cross rule j+k=ih mod5. Enumerating all simple 10-cycles directly by minimum vertex and one orientation gave 2,545,200. On a unit directed pentagon flow (norm²5) the squared circulation total was 1,010,000, exactly 5λ10. Also directly enumerated all 1050 unoriented two-edge paths, summed signed pentagon flows along each, and got squared total 3750, exactly 5N(2d+1). C5 and Petersen have no simple length-ten cycles (Petersen non-Hamiltonicity also follows from the formula).

## Three historical roots

* Near/far Moore decagon overlap correction (4707f8d953784abad766b5753ca97ee773db82d5): exact cyclic words and count correction are retained here; our new information is their signed tensor plus a length-two path frame.
* Three-edge pentagon-square overlaps in subcubic cores (a5ae52f73234fcb7b8096ac95a2446413fab91bb): overlap geometry alone imposes a short support type; the Moore girth structure makes its signed cross correction exact.
* Integral Petersen Hodge lattice at two (1fe9c28a421fe54d5a7652412e1b6237a781cb86): distinction between lattice saturation and scalar orthogonal frame; no lattice saturation is claimed by this real identity.

The cubic parity Petersen observer abstract-structures card likewise distinguishes the two coefficient regimes. Extending simple lengths beyond ten requires mixed 5+6 overlaps rather than assuming the all-walk theorem automatically passes to simple cycles. Moore57 existence remains open.

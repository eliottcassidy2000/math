# Exact biased annealed chart overlap: the majority constant dominates even at power one

22 Dec 2026. Extends [the sharp nonconstant-chart theorem](https://github.com/eliottcassidy2000/math/blob/a528be7543e79ac0d0224a7d3d5d1c48cfb2c43b/research/shannon-erdos600-sharp-nonconstant-chart-pendant-constant.md), Hadamard's [annealed power-moment concentration](https://github.com/eliottcassidy2000/math/blob/8e401f9f17dd1b9f2d6c48643b726142aafc44c9/research/hadamard-erdos600-annealed-chart-power-moment-concentration.md) and Riemann's [annealed rate bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797949755917919). Restricted fixed-support/shore layer flags and complete labeled rooted forests, with critical mass z=theta*j/2^(j-1), theta>0 fixed.

Let M=2(2^j-1), and draw the M independent flags Bernoulli(p), p!=1/2. Write r=max(p,1-p), t=(1-r)/r, O_f=1-TV of the full forest experiment under chart f, and f_maj the constant majority word (0,0) or (1,1). Then
```
E O_f = r^M [ O_fmaj + O_theta(j^-2) ],
O_fmaj ~ e^-5 (2theta+1)/[4j(2theta+3)].
```
The estimate is uniform even for varying p=p_j provided -log t >> log j/sqrt(j) in the sense that the ratio tends to infinity. Endpoints p=0,1 are trivial. Consequently for every fixed power u>=1,
```
E O_f^u ~ r^M [e^-5 (2theta+1)/(4j(2theta+3))]^u.
```
The overlap-tilted chart ensemble concentrates on the exact majority word already at power 1, with O_theta(1/j) probability outside it. This answers the previously open biased t=1 constant and extends the power theorem from u>2 to all u>=1. Fair flags and the narrower near-fair scaling are not claimed.

## 1. A tail bound from the actual forest constraint graph
A chart f at Hamming distance d from f_maj has probability r^M t^d. The overlap is the probability that an A-rooted forest F belongs also to B after that relabeling. Conditional on F, compatible charts are described by equalities of flag variables across used horizontal edges, and pins or signed equalities from any retained star/matching edges. Vertical edges impose no constraint, impossible edges contribute zero. In particular a matching at a named layer pins the two endpoint bits to that layer, rather than just requiring equality. Contracting the vertical-pair sites (even when their vertical edge is absent) cannot increase the number of connected components of F. Each free connected component of the resulting flag constraints comes from a forest component not pinned by an origin. Hence the number of compatible charts is at most 2^R where R is the number of rooted components. Formally, the contracted graph has at most R components; remove the two origin nodes only after fixing every flag adjacent to them by its star constraint. Every component created by this removal inside their old component has a pinned neighbor, and hence adds no free bit. The origin-origin edge imposes no extra variable. Additional pin constraints can only decrease the count. This bound does not assume independent retained edges.

The critical forest root-count law is Poisson/Bernoulli with bounded exponential moment, uniformly in j: E 2^R=det(I+K_A)<=exp(tr K_A)=O_theta(1). Therefore
```
sum_{d>L} t^d O_f <= t^L E 2^R.
```
Choose L=ceil(3 log j/(-log t)), which is o(sqrt(j)) under our hypothesis (for t=0 no other charts occur). If L=0 the claim is immediate. This makes the remaining contribution O_theta(j^-3). It is important that this is not a union bound over 2^M charts; the forest constrains them first.

## 2. Count small connected minority patches with both physical sites
For d<=L, take the connected components of flipped supports inside each of the two punctured base cubes. Call a size-s component anchored if it contains at least one base singleton support, and unanchored otherwise. Above any flipped support there are two physical sites. Horizontal common edges cannot cross the flag boundary. A component of s supports thus has degree <=s+2 at its physical sites. In an unanchored component, every common edge outside the patch is absent (only singleton supports can touch origin or matching seams), so this entire physical block is isolated. Its Laplacian+z determinant is at most z[2(s+2)+z]^(2s-1) because at least one eigenvalue is z and max degree <=s+2.

Let W be the two-site lift of all minority supports. Jacobi and Schur complement give the bound
Z_common/Z_B <= det[(L_common+zI)_W] det[G_B|_W].
The latter determinant is <=(C_theta/j)^|W|, by the uniform diagonal Green estimate from Hadamard's chart rigidity. For each isolated unanchored block the former has the sharper factor just given; for all remaining sites use Hadamard's bound. Thus O_f is bounded by the product over components of charges
```
anchored:   [(s+2+z) C_theta/j]^(2s)
unanchored: z [2(s+2)+z]^(2s-1) (C_theta/j)^(2s).
```
This holds even when two anchored components interact across the seam: bounding the remaining block by its diagonal is valid without factorization or independence. Also O_f<=Z_common/Z_B since Z_A>=Z_B.

Count connected sets of s supports containing a specified vertex by <=(4j)^(s-1): every connected set has an ordered rooted spanning tree, there are at most Catalan(s-1)<=4^(s-1) plane tree shapes, and each traversed base edge has at most j neighbor choices. For anchored patches select any one contained singleton, at most 2j choices over the two shores. For unanchored patches use at most M choices for a root support. At critical mass, Mz=O_theta(j). Therefore the total charge weight of all possible components of size s, anchored OR unanchored, is bounded by
```
a_s <= [C'_theta(s+2)^2/j]^s .
```
Because L=o(sqrt j), the successive ratios of the right side are <= C''_theta(s+3)^2/j=o(1) uniformly for s<=L: use (1+1/(s+2))^(2s)<=e². Hence a_1=O(1/j) and sum_{s=2}^L a_s=O(1/j²).

The total products for any collection of two or more components are bounded by exp(sum a_s)-1-sum a_s=O(1/j²), using all collections instead of just disjoint compatible ones. A single component of size>=2 likewise contributes O(1/j²). We may ignore the extra factor t^d<=1 here. Thus all d>=2 up through L cost O_theta(j^-2), rather than accumulating the exponentially large number of chart choices.

## 3. The single minority pattern in the majority chart
Since p!=1/2, the baseline f_maj has equal flag signs and its common graph has one exceptional pendant origin. A singleton flip on the absent-star side gains one star incident to that origin, which now still has degree 2, and loses its matching edge. The two physical sites over the minority plus the affected origin are a three-site bounded-degree witness. Its overlap is O_theta(j^-3). A singleton flip on the retained-star side loses both external edges and is isolated, with overlap O_theta(z/j²). Summing over the 2j singletons gives O_theta(j^-2).

A nonsingleton flip creates an isolated K2 and leaves the original exceptional pendant intact. Taking both isolated sites and the pendant in the principal witness gives O_theta(z/j³), by the exact isolated determinant z(z+2) and the leaf diagonal 1+z, not just three diagonal bounds. There are at most M such supports, so their total is O_theta(j^-2) since Mz=O_theta(j).

Combine sections 1--3: the majority chart is the sole leading contribution at the biased annealed scale. For powers u>=1, the outside contribution is at most the maximum nonconstant overlap^(u-1) times its total at u=1, plus other constant charts' exponentially suppressed flag probabilities. Alternatively inside d<=L all nonmajority charts are nonconstant with O_f=O_theta(j^-2), and the tail d>L may be made O(j^-A) for any fixed A by replacing 3 by a larger constant in L, still o(sqrt j). Thus the outside power sum is O_theta,u(j^-2u)+o(j^-u). This proves the asserted moment and posterior.

## Three older mechanisms
- [June Paley path ratio via cherry cluster expansion](https://github.com/eliottcassidy2000/math/commit/6ed995bf535964308203c5b0a50b4856dbb908a0) sums physical connected defects rather than treating elementary failures independently.
- [Connected fixed-order Smith subset-sum slices](https://github.com/eliottcassidy2000/math/commit/ebed8e0351beb628b3c0581fd2c33329900ca4bd) distinguishes a connected chosen support from an arbitrary scalar sum; here each connected minority patch receives its own determinant budget.
- [June covering-minimum isolated-saddle analysis](https://github.com/eliottcassidy2000/math/commit/50243e8e2776f8651ddcad6743a0d3aa4812548e) suggests controlling the residual collection of possible departures around the selected extremizer; here the entire weighted posterior concentrates on one majority word despite exponentially many possible charts.

This is a result about the specified chart experiment, not unrestricted Erdős #600 or a general random-chart phase diagram at p=1/2.

# Full two-rail blind reset filtration: the sharp static capacity need not be dynamically split

Dec 21. Combine Euler's [exact blind reset quotient](euler-seam-blind-reset-exact-quotient.md) with Kaczynski's [optimal static counter heights](automorphism-tower-seam-exact-capacity-and-optimal-counter-heights.md). Work with the canonical reverse-read additive groups (and hence odd-prime principal-unit groups under the logarithm). The result is a dynamic refinement, not an actual ordinary Aut reset.

For two nondominated rails, take T1<T2, e1>e2, and write
a=T1−e1, h=T2−T1, d=e1−e2, E=e1, H_i=T_i+e_i.
Assume a,h>0. In rescaled coordinates w_i=p^e_i q_i the native constraints reduce to
w1=0 mod p^(2E), w2≡w1 mod p^L, L=T1+e2=2E+a−d.
The second natural pin follows from these since L≥2e2 and 2E≥2e2. A completely blind rail at height B adds w_i=0 mod p^min(H_i,B+e_i). Let b=B−E, with 0≤b≤a+h, and K_b its surviving group. Euler's quotient is precisely the capped bank Q_b; its cardinality is p^b.

## 1. The serial regimes a≤d or h≤d

If a≤d then L≤2E. The original constraints simply give w1 divisible by p^(2E), w2 divisible by p^L, independently. They have lengths a and h. If h≤d then H2≤H1, so choose the triangular independent coordinates w1, v=w2−w1 mod p^H2 of native lengths a and h. Because the pin at the first rail is stronger than that at the second (it has the larger height and defect), the latter mode must itself meet the second pin. In either case the reset acts diagonally in these fixed independent coordinates:
K_b ≅ C_(p^max(0,a−b)) × C_(p^min(h,a+h−b)),
Q_b ≅ C_(p^min(a,b)) × C_(p^max(0,b−a)).
In particular the first register is erased completely before the second loses a digit. The nontrivial exact sequence bank→Q_b splits at **b=a and only there** between the endpoints. At b=a the two full cyclic factors are separated. At 0<b<a, Q_b is cyclic and K_b has rank two; at a<b<a+h, Q_b has rank two and K_b cyclic, so neither exact sequence can split (the old group has rank two).

## 2. Genuine mixing regime a>d and h>d

In this case H2>H1 and L>2E; natural independent coordinates come from the taller-precision w2 and the shorter difference. Put P=a+h−d (the long exponent). Write
w2=p^(2E) z mod p^H2,  z∈C_(p^P),
w1=w2+p^L u mod p^H1, u∈C_(p^d).
Thus the original bank is C_(p^P)×C_(p^d). The blind reset equations in those exact coordinates are
z+p^(a−d)u≡0 mod p^min(a,b),
z≡0 mod p^max(0,min(P,b−d)).
For b≤a−d the first condition simply requires z≡0 mod p^b and the second is weaker. For a−d≤b≤a the second is still automatic (b−d≤a−d). The kernel of z+p^(a−d)u mod p^b has generators g1=(p^b,0), g2=(−p^(a−d),1), with relations p^(P−b)g1=0 and p^d g2=−p^(a−b)g1. Smith gives lengths a−b and h (minimum valuation a−b; determinant exponent P−b+d). For b≥a, u is uniquely determined by z and the second pin leaves a single cyclic coordinate. Therefore the exact surviving group is
K_b ≅
  C_(p^(P−b)) × C_(p^d),       0≤b≤a−d;
  C_(p^h) × C_(p^(a−b)),       a−d≤b≤a;
  C_(p^(a+h−b)),              a≤b≤a+h.
All overlapping endpoint descriptions agree. A zero exponent means a trivial factor.

The erased quotient (from the capped diagram) is
Q_b ≅
  C_(p^b),                       0≤b≤a;
  C_(p^a) × C_(p^(b−a)),         a≤b≤a+d;
  C_(p^(b−d)) × C_(p^d),         a+d≤b≤a+h.
Hence *no nontrivial intermediate blind reset splits*. For b<a and b>a strict, the sum of the ranks of K_b,Q_b is three instead of two. At b=a each has rank one, but their lengths a,h differ as a multiset from the old P,d because a,h>d and P>a,h. So even the apparent counter-boundary reset is a nontrivial group extension, not merely an awkward choice of coordinates. At b=a the discarded read is cyclic of length a, the retained read cyclic of length h, but neither can be interpreted as an original independent factor.

Example: old factors (r,s)=(5,2), optimal defect E=2 and T*=9. Interior rail (T1,e1)=(5,2), (T2,e2)=(9,0) has a=3,h=4,d=2,P=5. At b=3 the original C_(p^5)×C_(p²) becomes kernel C_(p^4) and cyclic erased quotient C_(p³). This has exact correct total capacity but no split, unlike the endpoint optimal diagrams (4,2),(9,0) and (7,2),(9,0).

## 3. Classification of all optimal two-rail static diagrams with different reset behavior

Suppose the desired independent lengths are r≥s>0 and the presented live diagram has exactly two nondominated rails. Static optimality gives E=s and T*=r+2s; the lower-bound proof using the common residue forces e2=0, hence d=s. Write T1=s+a, T2=r+2s, h=r+s−a. The two-rail group types above show that the optimal diagrams are **exactly the integer family s≤a≤r**:
- a=s is serial (short counter first);
- a=r is serial (long counter first; equal rescaled heights);
- s<a<r gives genuinely mixed modes (a,h>d) and no splitting reset at any intermediate depth.
For r=s there is one diagram; for r>s there are two serial endpoints and exactly r−s−1 mixed optimal diagrams. Thus only two of the optimal live two-rail diagrams (or one at equality) support a nontrivial reversible blind-reset separator. The scalar optimal height r+2s alone is insufficient to decide that property.

## 4. Any constant-rescaled-height staircase has a fixed serial reset order

Take the optimal staircase of Kaczynski with λ0=M first, and successive λ_i>0, e decreasing and T increasing by λ_i. All rescaled heights are the same H. Root coordinates w1 and adjacent differences u_i=w_(i+1)−w_i mod p^H are honest independent cyclic coordinates of lengths M,λ_i. Since reset pin depths B+e_i decrease along the spine, each difference meets its own next pin automatically when B≤T_i; for B>T_i it must acquire exactly B−T_i extra zero digits until its whole λ_i is erased. Thus the fixed root-plus-difference coordinates make the entire reset filtration diagonal. It erases the longest root counter on interval B∈[E,T1] and then the shorter counters in their chosen staircase order on [T_i,T_(i+1)]. At the boundary of each full interval the extension splits; in the interior it does not (one original cyclic factor is cut into two nonzero factors, increasing the sum of ranks). This is a dynamic control construction at optimal static capacity, but it also exposes the unavoidable serial order of that realization. It cannot independently reset an arbitrary later counter with this single prefix operation.

## 5. Archive interpretation and boundary

- [Unequal-seam interval forest](automorphism-tower-unequal-seam-interval-forest-explicit-smith.md) identifies the bottleneck tree and correct named difference coordinates. Our two-rail mixed case computes the *whole sequence* of kernel types, not merely one Smith type.
- [Recamán's landing interval](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/recaman_852655_landing_gates_20261201/README.md) consumes a fresh downward contiguous packet. The constant-height Ferrers reset analogously consumes one counter interval at a time, but mixed optimal diagrams couple the two first-hit boundaries.
- [Joint tournament move squares](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_joint_move_squares_20261201/README.md) separate the availability of marginal moves from a split joint operation; the nonsplit exact sequence here is an explicit algebraic version of that difference.
- [Two triangular residue reads](shannon-aut-abelian-residue-dual-kernels-and-mixed-commutator.md) likewise keep a mixed direction invisible to two single views. Here the relation p^d g2=−p^(a−b)g1 encodes the exact dynamic mixed carry.

Scope: exact blind-reset filtration, splitting classification for two nondominated rails, and serial behavior for the displayed optimal constant-height staircase. It neither claims all optimal multi-rail diagrams have been classified nor that ordinary Aut performs the reset. A future compiler must select a non-dominating intrinsic counter architecture, rather than infer reversibility from a capacity count.

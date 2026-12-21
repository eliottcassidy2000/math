# An oriented repair excludes every rank-one support transvection

At full dyadic depth n=2r≥8, the [bare repaired support](https://github.com/eliottcassidy2000/math/blob/3ade4ecb0eebd51f05d6a7e0774b52794a75c93a/research/frobenius-dyadic-support-graph-affine-rigidity.md) admits a large group of affine shears. A chart with the pure Jordan clock admits **no rank-one linear shear**, even up to switching. More generally any admissible shear of rank at most r−2 must be alternating. If an admissible nonalternating shear has rank r−1 and kernel spanned by k, it must satisfy the named equation Lp=L₀(k+p), where L₀ is the invertible clock shear J^r. This is a uniform obstruction inside the affine support group and a step toward extending [the depth-eight intrinsic clock calculation](https://github.com/eliottcassidy2000/math/blob/ee3374545ce933229946e68d0445f6705f48e564/research/euler-frobenius-depth-eight-intrinsic-Jordan-clock.md) without imposing the clock on isomorphisms.

Write V=X⊕W with W=t^rV and W=X*. Here q(x,w)=α(x)+⟨p,w⟩+⟨x,w⟩, and the repair removes valuation r. Any linear shear fixing the quotient and fixing W pointwise has form
```
S_L:(x,w)↦(x,w+Lx),    L=Lᵀ,    diag(L)=Lp.
```
These conditions are necessary and sufficient to preserve the bare support. The clock element J^r=1+t^r is such a shear with L=L₀ invertible. A rank-one symmetric L is Lx=⟨x,w⟩w, and the support condition forces ⟨p,w⟩=1. Thus these are exactly the orthogonal transvections along the deleted middle directions.

## The clock reads the character of any extra shear

Let E be the marked signed translation extension, and E_W the preimage of W. It is abelian because W is isotropic. If S_L preserves the orientation up to switching, choose its signed permutation lift fixing the positive root; its induced automorphism of E will be denoted σ_L. On E_W it changes signs by a linear character χ_L of W. For any e projecting to (x,w), the image σ_L(e) is e times a lift of Lx, up to a sign. Applying σ_L twice shows
```
χ_L(Lx) = q(0,Lx) = ⟨p,Lx⟩.
```
Indeed the lift of Lx squares to that sign, and the square of σ_L is trivial because the underlying shear is an involution and the root is fixed. Invertibility of L₀ gives χ₀(w)=⟨p,w⟩.

Two such signed shears commute: their underlying shears commute, and the commutator is a root-fixed diagonal symmetry of the connected chart. Applying this to L₀ and L and comparing their action on e gives
```
χ_L(L₀ x) = χ₀(Lx) = ⟨p,Lx⟩.
```
Here the auxiliary lifts of Lx and L₀x commute in E_W, so the equation contains no omitted sign. Using symmetric L,L₀, the character χ_L is represented in X by L₀^(-1)Lp. Thus the sign on W is forced by the shear itself, not a free gauge.

## The fixed-direction read forces that character to vanish

For x∈ker L, every direction (x,w) is fixed by S_L. Its signed lift acts on this fixed subspace by a linear sign character, which vanishes on every retained direction there. For any nonzero x≠p in ker L, the retained w above x fill one affine hyperplane with difference space (x+p)^⊥. Consequently χ_L kills (x+p)^⊥. If dim ker L≥2 and p∉ker L, use two distinct nonzero x: their distinct hyperplanes span W and force χ_L=0. If p∈ker L, the entire lane over p is retained, and the same conclusion follows from that one lane. The clock equation therefore gives Lp=0. Combined with diag(L)=Lp, this is exactly the alternating condition. It prohibits every nonzero rank-one shear for r≥4.

When ker L=⟨k⟩ and Lp≠0, we know χ_L is nonzero and kills (k+p)^⊥, so its representing vector is k+p. This is the asserted equation Lp=L₀(k+p). Neither this necessary equation nor the alternating condition is asserted sufficient.

The distinction is a concrete marked-overlap test: a bare graph transvection can move each hyperplane consistently, while the signed clock forces a character detected on two **fixed** hyperplane lanes. The two-shore response idea becomes the sum of two hyperplane kernels; the Ferrers carry is the forced W-character; the Mac Lane distinction is that the underlying shears commute but their lifted comparison must also commute in the same marked frame. This does not yet prove all-depth intrinsic clock uniqueness.

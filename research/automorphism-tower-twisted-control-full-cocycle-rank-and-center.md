# Twisted translation module: exact center and full crossed-map parameter space

Kaczynski, 2026-12-21. Take the [tensor-valued successor of the decrement port](https://github.com/eliottcassidy2000/math/blob/57681ca0b953174d35a13b5c9aa2ed40674a0eec/research/automorphism-tower-decrement-outer-bit-regenerates-triangular-control-register.md) and [Euler's bulk transvection bank](https://github.com/eliottcassidy2000/math/blob/4a2e9bb226404d4e746a138a7d953c59309240be/research/euler-automorphism-tower-bulk-control-transvection-bank.md). The next needed calculation was the actual twisted module, not just its dimension. Here are exact center, module-centralizer and **full crossed-map** formulas; the last extends Lemma 5 of the [divergence manuscript](https://github.com/kr1staps237/Automorphism-Towers/blob/main/Divergence.pdf) to this bank. Full exhaustion of automorphisms moving the translation subgroup itself remains a separate task.

Use F2 throughout. Let m>=1 be the number of bulk transferred characters, l the external affine-factor count, t=l+1. Let V=F2^m, A=V^* the retained outer bank. The multiplicity module is
```
D=T ⊕ F2 u ⊕ V, dim T=t,
alpha:(x,s,v) -> (x,s+alpha(v),v).
```
The t trivial directions include the l external factors and the trivial X-sector bit from the previous step. Write K_D=D^A=T⊕F2 u; dim D=t+m+1 and dim K_D=t+1.

Let U be the current linear coordinate space, dim U>=4, B=U⊕F2 b its homogeneous module under P_U. In the actual successor H_tw=(B⊗D)⋊Gamma from the preceding notes, Gamma=G(U,Q,R,iota) uses the usual paper template and Q acts on D through the named outer bank A; the subgroup R acts trivially on D. The actions of P_U on B and A on D commute. The marked Q has Z(Q)=<z> as in condition (4) of the paper. Its distinguished X-sector acts trivially on D, and z is a commutator in X.

## 1. Center rank is exactly seven with the four affine factors

The center of Gamma is the line i(b), with i: B→Gamma the paper's equivariant embedding. This uses only the same marked Q-center calculation as the untwisted form. The line acts trivially on the translation module (its two realizations land in the inner kernel). Thus
```
Z(H_tw) = (B⊗D)^Gamma × <i(b)>
         ≅ (F2 b ⊗ K_D) × C2.
```
The first equality follows from the semidirect-product center test: a central element must have its Gamma component central and acting trivially, and its translation component invariant. The second follows by taking invariants first under P_U, then A, because their actions are independent on the separate factors. Accordingly
```
dim Z(H_tw)=t+2=l+3.
```
With l=4 the center is exactly C2^7, independently of m, even though the multiplicity module dimension m+6 grows. Its next ordinary affine-factor step has order ratio at least 2^(7(l-1)) (the remaining factor is |Out(H_tw)|). Thus this twisted state is genuinely nonterminal at the next step; no extrapolation of a scalar recurrence is needed.

## 2. Exact translation-module centralizer

Because End_(P_U)(B)=F2, commuting with the common P_U action identifies every endomorphism of B⊗D with a matrix acting on D alone. Commuting also with A gives End_A(D). In the ordered coordinates (u,T,V), the invertible elements are exactly
```
[ 1  beta  gamma ]
[ 0   G      C   ]
[ 0   0      I_m ]
G in GL_t(2), beta:T→F2, gamma:V→F2, C:V→T.
```
Indeed each bank displacement has image <u> and their common kernel is K_D. An invertible centralizer map preserves these, fixes u over F2, and its induced map on V=D/K_D must be identity since it commutes with *every named* alpha. Conversely the displayed matrices commute directly with all u alpha. Thus the module automorphism group has order |GL_t(2)|·2^(t+m+tm). The fixed plane of its action on K_D is exactly <u> (the GL_t actions and the beta shears remove every other common fixed direction).

If the bank itself is allowed to be conjugated, replacing the lower-right identity by GL_m(2) yields the normalizer of the bank in GL(D): it preserves the common line and kernel, and induces contragredient action on the named alpha parameters. In the actual group the permissible subset depends on automorphisms of the marked Q; the centralizer formula is unconditional.

## 3. Full crossed-map generalization of the manuscript's Lemma 5

For any module D as here, put M=B⊗D. Then as binary vector spaces
```
Z^1(Gamma,M) ≅ (U⊗D) ⊕ Z^1(Q,D).
```
Every such crossed map vanishes on the entire embedded B=i(B) of Gamma.

Proof: normalize a crossed map by subtracting the coboundary of a unique vector in U⊗D so its restriction to GL(U) is zero. This is the manuscript's Lemma 3, applied to each natural copy; the scalar copies have no cocycles since GL(U) is perfect. The normalized map is GL(U)-equivariant. On Q it must take values in b⊗D; write its D component mu, a crossed map on Q. On the covector subgroup W_U its U-component is a homomorphism into U⊗D and must vanish since W_U and U are nonisomorphic; the remaining homomorphism to the trivial GL(U)-module D vanishes too. On U⊗R the module action is trivial, so equivariance gives a contraction map 1⊗ell, with ell:R→D.

Using the identity w v w^-1=v iota(w(v)) from the manuscript, compatibility with the action on B requires ell=mu∘iota. The latter restriction is linear because R acts trivially on D, and is Q-equivariant by the crossed-map identity. Conversely, for every crossed mu on Q the normalized prescription
```
q(v y p)=(1⊗(mu|R))v + b⊗mu(y)
```
for v∈U⊗R, y∈Q, p∈P_U respects the product, the Q conjugations, and the covector relation, hence defines a crossed map. The removed coboundaries supply the unique U⊗D component. This proves exhaustion of the crossed-map space.

Crucially, mu(z)=0: the X-sector acts trivially on D, so mu restricted to it is a homomorphism and kills the commutator z. Substituting the two generators of i(B), namely U⊗z and z, into the formula proves the vanishing for normalized maps. Coboundaries vanish there as well because i(B) acts trivially on M. The original fixed-central-involution proof used exactly this vanishing. Thus that input to the proof survives the twist.

## 4. Evaluate Z^1(Q,D) for the actual bulk state

In the current state Q is of type C(U',Y_new,H_next) from the previous note. The twisted action factors through Y_new's outer bank. A crossed map Q→D kills the internal GL(U') (perfect), the V and W linear groups generated by its commutators, and hence j(C). It therefore descends to the product
```
(X/<z>) × (Y_new/H_next).
```
The X-factor acts trivially on D; its crossed contribution is Hom(X,F2)⊗D^A of dimension 3(t+1). More explicitly, commutation with the second factor forces its values to be A-fixed.

The named construction of Y_new gives a split extension of A by the inner auxiliary group Y_plus. The latter acts trivially on D. Its binary quotient after dividing out H_next is the module
```
V0 = F2 p_new ⊕ T0,
T0 = F2 p ⊕ A,    alpha:p↦p+alpha,   alpha:A↦A,
```
using the dual of the two-level character action in the bulk note. The mark H_next is in the derived subgroup, so removing it does not change this binary quotient. Thus the remaining crossed-map space is
```
Hom_A(V0,D) ⊕ Z^1(A,D).
```
This follows from the split extension: restriction to the base is an equivariant homomorphism and restriction to the complement is a crossed map; any such two choices extend by the multiplication formula.

First compute the Hom dimension. The trivial p_new maps freely into K_D. An equivariant map from T0 to D is determined by the image of p, which can be any element x+s u+v in D; then its image of alpha∈A is forced to be alpha(v) u. This is always an equivariant linear map. Hence
```
dim Hom_A(V0,D)=dim D + (t+1)=m+2(t+1).
```

For a crossed map on the elementary bank A, write q(alpha)=(x(alpha),s(alpha),v(alpha)). The quotient by u is trivial, so x:A→T and v:A→V are linear maps. The relation alpha²=1 forces alpha(v(alpha))=0; the commuting relations force alpha(v(beta))=beta(v(alpha)). Thus the bilinear form alpha(v(beta)) is alternating. Conversely any alternating bilinear form specifies v, and the u-coordinate can be any quadratic refinement of that form (two choices differ by a linear functional, giving m free bits). Equivalently the cocycle identity on s is s(alpha+beta)=s(alpha)+s(beta)+alpha(v(beta)). Therefore
```
dim Z^1(A,D)=tm + m + binom(m,2).
```
Combining the three contributions gives the exact count
```
dim Z^1(Q,D) = 5(t+1) + m(t+2) + binom(m,2),
dim Z^1(Gamma,B⊗D) = dim(U)*(m+t+1) + 5(t+1) + m(t+2) + binom(m,2).
```
For four affine factors t=5, the normalized Q count is 30+7m+binom(m,2). The alternating-form term is the first genuinely two-input information register produced by the bank, beyond the linear dimension. Its coordinates are the unordered pairs of named transvection directions, with zero diagonal, exactly as a signed tournament's free triangle/edge data arise from oriented comparisons. It is not a collection of independent scalar recurrence increments.

## 5. The next missing exhaustion condition is now narrower

The original Lemma 6 also had to prove that an arbitrary automorphism can be put into graph form relative to the translation subgroup. In the twisted case the translation decomposes into t fixed copies of B and one B⊗(F2 u⊕V) block, each with a unique minimal invariant central line. Moreover [P_U,M]=M, so every automorphic image of the translation has zero projection to the abelian bank A. These give useful restrictions, but we have not proved that the entire projected kernel is the old i(B) or classified every possible image of the twisted block. The exact center and crossed-map vanishing above supply the compatible pieces of that argument. One must keep the rank-one bank action and its alternating cocycles, not replace D by m+6 trivial copies.

## Archive connections

The [K4 local readout repair](https://github.com/eliottcassidy2000/math/blob/fe2cb970f8137403bbd418b45e7e9d54715d3e39/research/gilbreath-lucas-k4-four-optimal-parity-checks.md) uses unordered pair labels as an exact additional register. Here binom(m,2) alternating cocycle coordinates similarly emerge from keeping every transvection rather than independently counting its rank. The [Prym integral Smith law](https://github.com/eliottcassidy2000/math/blob/2cfca18a8d81ba8527e656079bd8eac898ca21bf/research/riesel-odd-prym-composite-clock-crt-integral-smith-law.md) separates aggregate multiplicities from the named nontrivial extension, as the center rank seven does from the variable bank dimension here. The [matrix flag dictionary](https://github.com/eliottcassidy2000/math/blob/486c38fe38602477ee0ebff309fced5fe2cab211/research/paley-octad-rank-one-idempotent-matrix-gluing-all-dimensions.md) is literally reflected in the endomorphism normalizer of the common image line and common kernel of the outer transvections.

This proves a compatible crossed-map parameter space for the next ordinary automorphism calculation. It does not establish a universal machine simulation or prove that this twisted state has the original scalar recurrence.

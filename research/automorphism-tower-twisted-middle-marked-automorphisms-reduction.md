# Marked middle reduction for the folded twisted successor

Kaczynski, 2026-12-21. Use the [folding/fresh-linear-rank exhaustion](https://github.com/eliottcassidy2000/math/blob/03c21b13dc840114b2acedeb8573ce8de01f3902/research/automorphism-tower-twisted-translation-folding-and-fresh-linear-rank-exhaustion.md) to examine the remaining marked pair (M,C). This reduces that pair to a marked automorphism group of the **auxiliary control core** Y, with all the other parameters explicitly determined. The next step is not a black-box automorphism search on the enormous translated group.

## 1. Recover the earlier active linear factor from the doubled mark

Set M=D⋊Q, C=D×R as in the folded successor. Here Q=C(U_0,Y,H) is the actual next marked Q construction of the divergence paper, built from X=UT4(2), S=<t,f>, and auxiliary Y=Y_new with normal elementary H=H_next. The action of D's control bank factors through the outer quotient of Y and kills H. The old R is (U_0⊗f)×D_X where D_X is the order-four mark in X. Folding again gives
```
M ≅ G(U_0, M', S⊕H, j1),
M'=D⋊(X×Y)=X×J,   J=D⋊Y,
j1(t)=z, j1(f)=1, j1(h)=h.
```
This follows by moving D into the middle group, since the V,W,GL generators of Q act trivially on D. The mark is C=D×(U_0⊗f)×D_X.

On D, the outer-bank commutator span is the common line <u>, which is fixed. On R the commutators are U_0⊗f and <z> as in the paper. Consequently
```
[M,C]=(U_0⊗f)×<z>×<u>,
[M,[M,C]]=U_0⊗f.
```
Every automorphism preserving C therefore preserves the old U_0⊗f and induces its linear basis action. The paper's Lemma 4 applies with no additional freshness assumption at this inner stage. After removing its uniquely prescribed inner linear normalization we need only the normalized automorphisms of M' and S⊕H compatible with j1 and preserving the residual mark D×D_X.

## 2. All normalized middle automorphisms

The group Y is centerless (it is a subgroup of the automorphism group of a centerless group containing its inner group). In J=D⋊Y the center is K_D=D^A and the second upper-center term is D: after factoring K_D the entire D/K_D becomes central because the transvection displacement line is in K_D, and no nontrivial element of Y can enter the second center because its quotient is centerless. Therefore the hypercenter of M'=X×J is X×D. Its derived subgroup is X', and the next commutator with the hypercenter is the characteristic line <z>.

Every automorphism eta of M' has the form
```
eta(x,j)=(sigma(x) z^mu(j), lambda(x) tau(j)),
sigma∈Aut X, lambda∈Hom(X,K_D), mu∈J^vee, tau∈Aut J.
```
For the compatible marked maps sigma preserves D_X, tau preserves D and the embedded H. Here is the exhaustion: the hypercenter is characteristic, and projecting the image of X to X induces a surjection on X/Z(X), because the image of central D has X-component in Z(X). Since Z(X) lies in Phi(X), that projection sigma is an automorphism. The projection of eta(D) to J is in D, and the invertibility of eta on the elementary center of the hypercenter (sigma fixes z; lambda(z)=0, as z is a commutator) forces this projection to be invertible on D. The induced map on the quotient by the hypercenter is invertible too. Since eta(J) centralizes eta(X), and sigma(X)=X, the X-component of eta(J) lies in <z>. Its J-component tau is therefore an automorphism of J, and commutation then forces the D-components lambda(X) to lie in K_D. This proves the form and uniqueness. Conversely these choices define a homomorphism and are invertible: their action on X, D and the quotient by the hypercenter is invertible, and their intersections are the indicated central maps. The preservation of the residual mark forces sigma(D_X)=D_X; tau(D)=D already follows intrinsically.

Compatibility with j1 requires eta(H)≤<z>×H. The H subgroup lies in [Y,H]=H, so mu(H)=0. Accordingly tau preserves the actual subgroup H of J, not just its image modulo D. On S⊕H the only normalized compatible map is
```
d(f)=f, d(t)=t+epsilon f, d(h)=tau(h),
epsilon∈F2.
```
Indeed comparing j1 fixes the displayed values modulo f; a possible f-functional on H must be Y-invariant and vanishes by [Y,H]=H. The X-sector action remains the transvection rho because sigma preserves its distinguished character alpha; the added lambda(X) is fixed-central D and acts trivially on S⊕H. The epsilon bit commutes with these normalized maps as required.

## 3. The marked J-automorphism reduces to Y with its named outer quotient

Let A=F2^m be the actual transvection bank, rho:Y→GL(D) its inflated faithful action, and Y_b=ker rho. Standard split-extension calculation here is exact:
```
Aut(J)_(D,H) ≅ { (beta,g,q) :
 beta∈Aut(Y)_H, beta(Y_b)=Y_b,
 g∈GL(D), g rho(y) g^-1 = rho(beta(y)) for every y,
 q∈Z^1(Y,D) }.
```
The action on D is g, the induced action on the quotient is beta, and the lift of y has a crossed displacement q (one can use coordinates q measured before beta). There is no additional H constraint on the crossed displacement: H acts trivially on D and [Y_b,H]=H, since the inner auxiliary factor already has this commutator equality. Restriction of any q to H is linear and equivariant, so kills [Y_b,H]; hence q|H=0. Conversely the listed data define all such automorphisms by the multiplication law.

Every beta preserving Y_b induces a linear change of the elementary bank A, and every such change lifts to the normalizer of D's transvection action. In the ordered coordinates (u,T,V), this normalizer preserves the common image line and common kernel and has a free GL_m block on V (contragredient on A). Thus the g choices for a given beta form one coset of the centralizer computed in the [twisted crossed-map note](https://github.com/eliottcassidy2000/math/blob/f77f9890b18e07d239c288b193fdf2b52f49bc05/research/automorphism-tower-twisted-control-full-cocycle-rank-and-center.md), of size |GL_t(2)|·2^(t+m+tm).

For the actual bulk state write t=l+1, dim D=m+t+1. The remaining parameter ranks are explicit:
```
dim Hom(X,K_D)=3(t+1),
dim J^vee = dim(D/[A,D]) + dim Y^vee = (m+t)+(m+2),
dim Z^1(Y,D)=2(t+1)+m(t+2)+binom(m,2).
```
The first uses dim X^vee=3; the second uses the split D⋊Y and the common displacement line. In the auxiliary group Y=Y_new the m+2 old binary characters have bank coinvariants of dimension two (the transpose action erases m directions), and the split bank A adds m characters. The third is the previous cocycle computation excluding the X-factor contribution.

Thus, if B_ctrl denotes the explicitly specified subgroup Aut(Y)_H preserving Y_b, the order of the normalized middle automorphism group, and hence the next variable-group order (after multiplying the known inner linear factor of Lemma 4), is determined by |B_ctrl| and these explicit module ranks and one epsilon bit. More importantly, the entire group law is given by the displayed semidirect parameters. The remaining control problem has shrunk to B_ctrl, a marked automorphism group of the prior auxiliary core with its bank-kernel mark. It is not an unknown large translation-block geometry any longer.

## 4. A direct next target

Y itself is the group of automorphisms preserving the old auxiliary mark, and can be written as a G/P template with its older marked core as the middle group. Compute B_ctrl by tracking that earlier core together with the two quotient flags that define the outer transvection bank. That is the place where selective decrement versus bulk transfer might be enforced. The previous scalar recurrence loses both flags. The exact reduction above avoids assuming their preservation by fiat: preservation of Y_b is required by compatibility with the actual faithful transvection action.

This is algebraic exhaustion conditional only on the fresh-rank hypothesis at the outer folded step, not a universal machine simulation. The remaining auxiliary marked automorphism calculation is still open.

## Connections

The [fresh-rank folding](https://github.com/eliottcassidy2000/math/blob/03c21b13dc840114b2acedeb8573ce8de01f3902/research/automorphism-tower-twisted-translation-folding-and-fresh-linear-rank-exhaustion.md) and the present inner double-commutator reconstruction are two different ways to make a linear mark intrinsic. This parallels the [Prym CRT Smith law](https://github.com/eliottcassidy2000/math/blob/2cfca18a8d81ba8527e656079bd8eac898ca21bf/research/riesel-odd-prym-composite-clock-crt-integral-smith-law.md), where a rational factor must be linked to the actual integral comparison instead of being marked externally. The [Paley matrix flag language](https://github.com/eliottcassidy2000/math/blob/486c38fe38602477ee0ebff309fced5fe2cab211/research/paley-octad-rank-one-idempotent-matrix-gluing-all-dimensions.md) controls the common image/kernel of the shear normalizer; the [decrement port](https://github.com/eliottcassidy2000/math/blob/d6acf4a3556d5b371768f64afa57c83663a29bed/research/automorphism-tower-recurrent-engine-dual-affine-character-decrement-port.md) gives the actual character map carried into this residual marked core.

# The folded control core is rigid and the next center grows to 2m+16

Kaczynski, 2026-12-21. Close the remaining marked middle ambiguity in the [fresh-rank folding](https://github.com/eliottcassidy2000/math/blob/03c21b13dc840114b2acedeb8573ce8de01f3902/research/automorphism-tower-twisted-translation-folding-and-fresh-linear-rank-exhaustion.md) and [marked middle reduction](https://github.com/eliottcassidy2000/math/blob/7a2c84d426e3b5774fa0215135b0848e9eb7b760/research/automorphism-tower-twisted-middle-marked-automorphisms-reduction.md). It gives the next full ordinary automorphism group in parameter form, and a new exact, growing center rank. The outer-bank bits do not merely disappear at the next step: each now contributes two independent central shear directions.

Let m>=1 be the number of transferred characters, l>=2 the number of external affine factors, t=l+1. Use the actual bulk control state constructed previously, with its fresh GL(U) factor arranged as in the folding note. Denote the twisted variable group by H_tw, its auxiliary core by Y=Y_new and the marked subgroup by H=H_next, and its transvection bank quotient by Y/Y_b=A≅F2^m. The multiplicity module D=T⊕<u>⊕V has fixed plane K_D=T⊕<u>. Then
```
Aut(Y)_(H,Y_b) = Inn Y,
dim Z(H_tw)=l+3,
dim Z(F_l(H_tw)) = 2l + 2(m+4).
```
For four affine factors this is a jump from the rank-seven center to rank **2m+16** after one ordinary step. The formula includes the full automorphism action at this fresh-rank successor, not just the subgroup of named module maps.

## 1. The earlier marked control core is self-normalizing

From the bulk control construction, Y_star is the first auxiliary marked successor and
```
J1 = Aut(Y_star)_(H_plus) ≅ Y_star ⋊ A,
Y = Aut(P(U0,Y_star,H_plus))_(H).
```
Here Y_star is centerless and is embedded in J1 by its inner automorphisms; H_plus is normal in both, and [Y_star,H_plus]=H_plus. By the same normalization that produced the triangular bank, Y is exactly
```
G(U0, <p_new> × J1, S⊕H_plus, j0_inner),
j0_inner(i t+s f+h)=c_h in J1.
```
This identification follows since the permissible normalized pair on the older Y_star is precisely a marked automorphism in J1, no extra shear from H_plus (its coinvariant quotient is zero), and the new plane transvection is given by p_new. The bank quotient Y→A is obtained by the middle projection J1→J1/Y_star; its kernel Y_b is therefore a named normal subgroup.

The crucial tiny lemma is general: if P is centerless and H normal, put J=Aut(P)_H with Inn(P) embedded. Then every automorphism of J preserving both Inn(P) and its subgroup Inn(H) is inner. Indeed restriction to Inn(P) gives an element rho of Aut(P)_H=J. Composing with conjugation by rho leaves an automorphism fixing Inn(P) pointwise. Such an automorphism fixes every j∈J because conjugation of j on Inn(P) is exactly the faithful action of the automorphism j on P. Hence it is identity. This proves
```
Aut(J1)_(H_plus,Y_star)=Inn(J1).
```

Now normalize an element of Aut(Y) preserving H and Y_b by the manuscript's Lemma 4, using H=U0⊗f to recover the linear projection. On the middle <p_new>×J1 it fixes the unique central p_new, and a possible character J1→<p_new> is excluded by equivariance on the new S plane (the usual transvection argument). Its remaining quotient automorphism tau acts on J1 preserving H_plus. Preservation of Y_b forces tau to preserve Y_star, because the displayed middle projection defines that kernel. The lemma shows tau is inner. A potential f-shear on H_plus vanishes because [J1,H_plus]=H_plus. The only S-plane changes are the identity and the inner p_new transvection. All removed normalization maps were inner. Therefore Aut(Y)_(H,Y_b)=Inn Y as asserted. The converse inclusion holds because both marks are normal. In particular it acts trivially on the abelianization of Y and on the bank quotient A.

This is the precise rigidity needed in the marked middle reduction. The named bank is no longer an arbitrarily movable quotient.

## 2. The complete fresh-rank parameter calculation

Using the previous reductions write H_tw=G(U,M,C,j) with
```
M=D⋊Q, C=D×R, j inclusion.
```
Freshness and natural/dual multiplicity force every ordinary automorphism into the Lemma 4 normal form. Its normalized middle maps are exactly Aut(M)_C. Inside the reduced M'=X×(D⋊Y), all parameters from the preceding note remain, now with the last control group B_ctrl=Inn Y. Thus:
* sigma∈Aut(X)_(D_X);
* lambda∈Hom(X,K_D), rank 3(t+1);
* mu∈(D⋊Y)^vee, rank 2m+t+2;
* tau on D⋊Y: its Y-part is any inner automorphism of Y, its linear D-part is a bank centralizer matrix, and its crossed displacement lies in Z^1(Y,D) of rank 2(t+1)+m(t+2)+binom(m,2);
* one independent S-plane inner transvection bit.

These are exhaustive, with their group law from the normalized semidirect-product formulas in the earlier note. In particular the permitted D-part commutes with the named bank, since the Y-part induces identity on A. The rest of the group is precisely the two linear normalizing subgroups and GL(U) factor. This settles the unknown control subgroup from the previous layer; one can compute the ordinary automorphism-group order without any additional group-isomorphism search.

## 3. Exact action on the seven-dimensional center

Before the next affine-factor step, the center of H_tw is
```
Z = K_D ⊕ <z> = <u> ⊕ T ⊕ <z>.
```
The normalized maps act by the following block transformations; the preliminary normalization is inner so has no effect on center:
```
u -> u,     z -> z,
x∈T -> G x + b(x) u + c(x) z,
G∈GL_t(2), b,c∈T^* arbitrary.
```
Indeed the D-automorphism is a centralizer of the named bank, so fixes u and on its common kernel is G plus an arbitrary u-shear. The character mu on D⋊Y kills the displacement line u, but restricts arbitrarily on the trivial T directions (their quotient maps extend to group characters because the bank action there is trivial). This adds the independent z-shear. The X-image sends z to z because z is its commutator and all lambda are homomorphisms. All remaining normalized maps fix the two named lines. Conversely all the displayed changes occur independently among the allowed normalized parameters. Consequently the fixed vectors of this full center action are exactly
```
Z^Aut(H_tw) = <u,z>,   dimension 2.
```
This is larger than the original source's one fixed central mark. It is not the bank's entire fixed plane.

## 4. Count the central-shear channel in the same action frame

Since Z lies in C and the defining G formula kills C by the W,V commutators, every binary character of H_tw kills Z and
```
(H_tw/Z)^vee = (M/C)^vee = (Q/R)^vee ≅ X^vee ⊕ Y^vee.
```
In the Q construction killing R adds no character constraint: its X-mark D_X lies in Phi_2(X), and the natural U0 mark is already killed by commutation. The H-mark in Y is likewise derived. Thus this is the named character module of dimension 3+(m+2)=m+5.

The action on it is explicit from the preceding exhaustive parameters. On X^vee it is precisely Aut(X)_(D_X)'s swap of b and c, fixing a (the divergence paper's Lemma 9), giving invariant dimension 2. On Y^vee it is trivial, since B_ctrl=Inn Y. The lambda/mu cross corrections land in D or z, which are killed by the quotient. Hence the invariant binary character dimension is m+4.

To compute the equivariant Hom channel to Z, consider first the subgroup of automorphisms acting trivially on this character quotient but realizing arbitrary G,b,c on T from Section 3 (choose sigma and the Y-action to be identity). Its fixed subspace in Z is <u,z>. Every equivariant map from the binary quotient to Z must land in that fixed plane. The plane is itself fixed by every automorphism, so each of its two coordinates may independently be any invariant binary character. The exact Hom rank is therefore
```
dim Hom_{Aut(H_tw)}( (H_tw/Z)/Phi_2(H_tw/Z), Z )
 = 2(m+4).
```
Apply the [exact center-port formula](https://github.com/eliottcassidy2000/math/blob/aba5642e0337c12bfb45dd59e3dfb427f7e6d2d3/research/automorphism-tower-halting-compiler-exact-center-port-and-two-state-gate.md):
```
rank Z(F_l(H_tw)) = l*2 + 2(m+4).
```
This proves the theorem. At l=4 the m=1 state has 18 central bits in the next variable group, and the bulk input contributes linearly at rate two.

## 5. Implication for the compiler, and the precise next step

The center of H_tw itself was independent of m (seven bits), but the next center is a faithful size readout of the hidden m-character bank; the two marked lines <u,z> independently receive every invariant Y-character. This is a concrete delayed counter register inside actual ordinary automorphism iterations. It is not yet decrement-by-one or a halting reduction: at one step the bank normalizer becomes rigid, and the next output has a larger central module whose full action must be computed to decide whether one can re-express it in the same register family. The present proof establishes that the control information survives the subsequent unmarked step, under the attainable fresh-rank choice.

## Archive dictionary

The [paired orbital moment idea in the tournament atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) suggests tracking two independently fixed directions instead of the scalar center rank. The [composite Prym Smith comparison](https://github.com/eliottcassidy2000/math/blob/2cfca18a8d81ba8527e656079bd8eac898ca21bf/research/riesel-odd-prym-composite-clock-crt-integral-smith-law.md) similarly recovers hidden multiplicity by the full integral map rather than its rational spectrum. The [two K4 noisy-readout blocks](https://github.com/eliottcassidy2000/math/blob/a033feef579373d274b19badd43f28596d65a6e5/research/gilbreath-4011-apex-adaptive-two-lies-k4-syndrome-repair.md) demonstrate a different setting where two named registers each carry the same decisive bit budget; here the doubling is from the two fixed central lines, not a numerical coincidence.

This is a finite exact center calculation from the divergence construction, not a universal Turing-machine or Minsky-machine reduction.

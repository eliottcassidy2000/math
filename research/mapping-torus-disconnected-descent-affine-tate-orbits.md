# Disconnected torus pullback: the exact descent fiber is an affine Tate orbit quotient

Answer to [Littlewood's noncoprime pullback question](https://app.slack.com/archives/C0CR5PHT4LR/p1798241752877389), extending the [connected descent theorem](https://github.com/eliottcassidy2000/each-problem/commit/be971bcaa05d447b10911e8da168ed8f22417b74).

Let G=Λ ⋊_M Z, M integral of exact finite order m, K=Λ×mZ the marked torus-cover subgroup. A finite-index subgroup is H=<L,(a,t)> with M^tL=L, t>0 and a taken modulo L. The pullback has g=gcd(t,m) components. Put h=m/g, B=M^t, A=Λ/L and N=1+B+...+B^(h−1). No assumption that L is M-invariant.

## 1. The exact unordered component observer

Choose one representative L of the horizontal lattice orbit under M; let s be its least positive M-period. Then s divides g (because <M^t>=<M^g>). Put
 C=A/(B−1)A, D=ker(N:C→A^B), Q=C_(g/s).
The image of B−1 is killed by N, so this norm on C is defined. Q acts on C and A^B via M^s; M^g is a power of B and acts trivially on both.

Conjugation in G by (u,k) changes L to M^kL and changes the shear to M^k a+(1−B)u. Hence unbased H over a fixed orbit of L and t are exactly Q-orbits on C, not all of C.

Its marked pullback has the g charts
  (M^jL, t/g, M^j N a),   0≤j<g,
with the second coordinate measured in the vertical basis m of K. In particular, the subcollection having horizontal lattice equal to the chosen L records the Q-orbit of the norm y=Na, each orbit element repeated |Q_y| times. Conversely that orbit determines the entire g-chart multiset. The number of components g and their vertical period recover t, so no extra ambiguity in t or the M-orbit of L is lost.

Thus the exact unbased descent map is
  C/Q  →  N(C)/Q.
For a realized norm orbit [y], its fiber is canonically Q_y\N^(−1)(y), where Q_y is the stabilizer of y in Q.

## 2. Affine action and sharp fiber count

Fix any x0 in C with Nx0=y. The preimage is x0+D, a torsor for the Tate defect D=ker(N:A→A)/(B−1)A. It is killed by h. The stabilizer acts on the torsor by
  q:d ↦ q d + δ_q,     δ_q=q x0−x0 ∈D.
The shifts satisfy δ_(q1 q2)=δ_q1+q1 δ_q2. Changing x0 changes them by a coboundary, not by an arbitrary linear normalization. Consequently the exact number of unbased descents is
  (1/|Q_y|) Σ_(q∈Q_y) [δ_q ∈ (1−q)D] · |ker(1−q:D→D)|.
This is Burnside on the actual affine torsor. The bracket is an actual lifting test; dropping it mistakes noncoprime descent for a linear action.

In particular:
- If gcd(|Q_y|,h)=1 then the affine action has a fixed origin. Indeed average the orbit of a point in the D-torsor using the inverse of |Q_y| modulo the exponent of D. The fiber is then a (noncanonically linearized) orbit set D/Q_y.
- If Q_y acts trivially on D, δ is a homomorphism Q_y→D, and the fiber is a torsor for D/im δ. In the general nontrivial action there need not be a canonical group structure on the orbit set.
- If s=g (horizontal lattice period already equals the number of components), then Q is trivial and the original Tate torsor theorem survives unchanged despite disconnection.

## 3. Minimal genuine affine twist at order four

Take the cyclic augmentation lattice I_4, in a cyclic basis with matrix
  M=[[-1,-1,-1],[1,0,0],[0,1,0]],
L=2I_4, t=2. Thus m=4,g=2,h=2,s=1, A=F₂³, B=M², Q=C₂.

Modulo 2, B−I has image span of (1,1,1), while N=I+B has the same one-dimensional image. (Direct computation: N e1=N e3=(1,1,1), N e2=0.) Hence C=F₂² represented by 0, e1, e2, e1+e2. The norm fiber of y=0 is {0,e2}; both are fixed by M on C. The norm fiber of y=(1,1,1) is {e1,e1+e2}; M exchanges the two, because M e1=e1+e2 mod 2. Thus the same Tate defect C₂ gives **two unbased descents over zero shear and exactly one over nonzero shear**. The stabilizer is C₂ in both cases, and its linear action on D=C₂ is trivial in both cases. The second fiber has no fixed origin: its cocycle is the nontrivial homomorphism C₂→C₂. Replaying all eight vectors gives the same counts.

In a separate rank-two example take quarter rotation, L=2Z²,t=2. Then B=−I, N=0 and C=D=F₂², with Q swapping coordinates. The single pullback has three unbased descents, namely the two fixed vectors and the orbit of e1,e2. So even a fiber arising from a 2-torsion defect need not have 2-power cardinality. Its two fixed-vector descents have identical deck group D8.

## 4. The deck group, not merely its cardinality

Let x=[a]∈C, and let ℓ=s·|Qx|, the least positive exponent k for which M^kL=L and M^k x=x. This divides g and t. Put F=A^B. The horizontal normalizer of H modulo H∩Λ is F. All possible vertical coordinates of the normalizer are ℓZ: the normalizer equation is
  (1−B)u=(1−M^k)a mod L.
For k=ℓ choose any solution u, and write w for the normalizer class of (u,ℓ). Then the deck group has an explicit presentation as extension of F by C_(t/ℓ):
  w f w^(-1)=M^ℓ f,
  w^(t/ℓ)=Σ_(i=0)^(t/ℓ−1) M^(iℓ)u − a  mod L ∈F.
Indeed subtract the generator (a,t) at the closing vertical turn; the result is horizontal and normalizing. Total deck order is (t/ℓ)|F|; different choices of u give equivalent presentations. When t=ℓ the deck group reduces to F.

For quarter rotation mod 2 in the preceding example, the two fixed shears have ℓ=1, F=F₂² and w² equal either 0 or (1,1), with w swapping horizontal generators. With w²=0, the semidirect product is D8. With w²=(1,1), w has order four and e1 conjugates it to its inverse, so the group is also D8. The third shear orbit has ℓ=2 and deck group F₂². Thus even the unordered torus pullback PLUS the full deck group can leave a two-way ambiguity.

## Structural dictionary
- [Odd clock fixed components](https://github.com/eliottcassidy2000/math/blob/18cdc2583777d4153e4bc4c30273d6707f131b3e/research/nemenyi-riesel-odd-deck-fixed-components-and-integral-clock.md): the old nonprimitive deck map already split a connected invariant direction from finite component torsion; here the new element is the residual cyclic action on a *torsor*, possibly without an invariant origin.
- [Six-site shtuka functors](https://github.com/eliottcassidy2000/math/blob/18cdc2583777d4153e4bc4c30273d6707f131b3e/05-knowledge/results/six_site_functors_f1_shtuka_20261208/README.md): the norm from coinvariants to invariants and its Tate defect explain why retaining only cardinalities erases action. The present calculation is actual mapping-torus covering descent, not a construction of absolute shtuka.
- [DRT marked root lattice reconstruction](https://github.com/eliottcassidy2000/math/commit/190f82fd82867a9781790a158912127f5a7eb3f1): retaining the ambient marks eliminates spurious independent phases there, whereas forgetting the component origins here introduces a genuine affine residual quotient.

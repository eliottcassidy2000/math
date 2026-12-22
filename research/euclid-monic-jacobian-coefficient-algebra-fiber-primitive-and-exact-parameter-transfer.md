# Monic Jacobians: coefficient algebra descent, full fiber-mark obstruction, exact parameter transfer

Extends [Weil's monic Laurent response](https://github.com/eliottcassidy2000/math/blob/5867218b1fc36386500f2c7fc6b40614cb27ff74/research/weil-keller-monic-cubic-laurent-response-and-graded-image-dictionary.md) and [Riemann's composite-power normal fiber argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797945963228449). Work in characteristic zero over C, with J(P,Q)=P_x Q_u−P_u Q_x. The following is an all-degree obstruction and exact image transfer for monic P, not the planar Jacobian conjecture.

## 1. Recover the primitive from the coefficient algebra

Let P=u^r+a_1(x)u^(r−1)+...+a_r(x), r≥2, and B=C[a_1,...,a_r]⊂C[x]. If J(P,Q)=g(x) for polynomial Q, then

    Q ∈ B[u],      there exists G ∈ B with G'=g.

The second assertion is stronger than divisibility of g by a common derivative. In particular a constant nonzero bracket implies B=C[x]. No bound on deg Q is needed.

Proof: as in Weil's criterion use v=P^(1/r)=u+O(1). Both v(u) and its inverse u(v) have coefficients in B, by formal binomial series/reversion over a characteristic-zero coefficient ring. At fixed v,

    ∂Q/∂x|_v = −g/P_u = −(g/r) v^(1−r)+O(v^(−r)).

Thus every nonnegative Laurent coefficient of Q(v) is a constant. Let S(v) be that polynomial part. Substituting v(u), the omitted negative powers remain strictly negative in u, so Q=[S(v(u))]_+∈B[u]. Substitute back u(v): now every coefficient of Q(v), including c(x)=[v^(1−r)]Q(v), belongs to B. Comparing the displayed leading derivative shows c'=−g/r. Take G=−r c. If g=c_0≠0 constant, G=c_0 x+constant, so x itself belongs to B. This is a literal coefficient-algebra decoder, not a statement about field generation.

The same necessary condition applies to *every* monic shear u↦u+T(x), which has determinant1 and preserves x-only bracket. In particular first depress P, i.e. eliminate a_1 by a shear; the coefficient ring of the depressed polynomial must also be C[x] for a constant Keller bracket.

### Exact finite test for coefficient-ring fullness

When at least one a_i is nonconstant, B=C[x] iff the finitely many polynomials in C[X,Y]

    Δ_i(X,Y) = (a_i(X)−a_i(Y))/(X−Y)

have NO common zero. At X=Y use the derivative. Necessity follows by differentiating or comparing evaluations of a polynomial expression for x in the a_i.

For sufficiency, one nonconstant coefficient implies C[x] is finite integral over B (normalize that polynomial to monic in x). For each maximal ideal m of B, lying over gives a point x_0 in C[x]; its fiber is the solutions of a_i(x)=a_i(x_0). No off-diagonal common zero gives unique point, and no diagonal zero says at least one a_i'(x_0)≠0. Hence m C[x]=(x−x_0), and C[x]/mC[x]=C. Since B surjects onto that one-dimensional fiber, M=C[x]/B as a finite B-module satisfies M/mM=0 at every maximal ideal. Nakayama gives M=0. This also supplies a concrete polynomial-ideal emptiness test (e.g. Gröbner/unit ideal) independent of any Q degree.

### Coefficient collision and jet marks

If a_i(a)=a_i(b) for all i, a≠b, any output g satisfies the exact integral condition ∫_a^b g(x)dx=0, since G∈B. If all coefficient jets at x_0 are constant modulo (x−x_0)^e, then g vanishes to order at least e−1 there. More generally any pair of ring maps from C[x] to an algebra, including a nonreduced jet algebra, agreeing on every a_i agrees on G and on all coefficients of Q. Thus the primitive preserves the actual coefficient fibers, not just the generic point or Jacobian degree. A finite family of disjoint multi-point collision classes of sizes n_i imposes at least Σ(n_i−1) independent linear constraints on g, because arbitrary primitive values at the named points can be interpolated. Ramification adds the corresponding Hermite derivative conditions. Constant failure can occur EVEN when the a_i' have gcd1, because a node identifies distinct points rather than a tangent.

### Sharp immersed nodal family

Choose a nonconstant squarefree H with d≥2 distinct complex roots, and let R=u+xH, P=R^r+H (r≥2). Its coefficient algebra is exactly B=C[H,xH]: recover xH from the u^(r−1) coefficient and H from the constant coefficient minus (xH)^r. The coefficient map identifies all d roots of H, while the derivatives have no common zero: a zero of (xH)' and H' would give H=H'=0. Thus a common-derivative test alone misses the obstruction. If g is nonzero, its primitive has equal values at the d roots, so deg g≥d−1. The bound is achieved by Q=R, with J(P,R)=H'. This supplies an exact family whose collision obstruction is sharp at every monic degree, independently of r. After depressing the chart B becomes the smaller C[H]; this explains how a translation can hide the underlying ramification.

## 2. Weighted coefficient decoding bounds the mate degree

Give universal coefficient a_i weight i, and u,v weight1. Formal binomial composition/reversion respects weights (substitute a_i↦λ^i a_i). For each nonnegative grade j, the u-polynomial part of v^j has total weight j; its coefficient at v^(1−r) after inverse substitution is a universal weighted-homogeneous polynomial of weight j+r−1 in the a_i. Consequently if deg_u Q=N, the primitive G can be represented by a polynomial in the a_i of weighted degree ≤N+r−1.

Let W be the least weighted degree of a coefficient expression for a primitive of g (constants irrelevant). Then every such Q obeys N≥W−r+1. For constant nonzero g this is the least coefficient-expression weight for x. This is distinct from bare field generation, and gives a necessary physical degree/observer budget even when B=C[x].

Example: r≥3, P=u^r+x^d u^(r−2)+(x^(dk)+x)u^(r−3), d,k≥2. The coefficient algebra is C[x] since x=a_3−a_2^k, yet the least weight of x is exactly 2k. Indeed every monomial a_2^i a_3^l of weight <2k has i<k, and distinct such monomials have distinct top x-degrees d(i+kl); no cancellation can yield x. Any constant mate would require deg_u Q≥2k−r+1. This does not assert a mate exists (in the cubic case Weil rules it out); it shows why adding a full-generation check is not the whole proof.

## 3. Exact parameter transfer, including Riemann's exceptional composite power

Let P=F(A(x),u) with nonconstant A and F(z,u) monic in u of degree r≥2. Define I(F)={h(z): J_(z,u)(F,W)=h(z) for some W∈C[z,u]}. Descent gives Q∈C[A(x),u], since B⊂C[A]. As substitution of a nonconstant polynomial is injective, write uniquely Q=W(A(x),u). Chain rule gives the EXACT image, not merely lower bound:

    I(P) = A'(x)·{h(A(x)): h∈I(F)}.

This is also true after any polynomial translation in u (undo the shear to apply the proof). Therefore a constant mate forces A linear, but for nonlinear A distinct intrinsic image degrees may give a larger gap than d−1, as in Weil's cubic line families.

For R=u^m+A(x), P=R^k+Bu+C with B nonzero,C constant,mk≥2, use z for A. The map (z,u)↦(p=F(z,u),R=u^m+z) is a polynomial automorphism: u=(p−R^k−C)/B, z=H(p,R)=R−((p−R^k−C)/B)^m. In this chart J_(z,u)(p,R)=−B. Thus I(F)=C[z] exactly, because for any h(z) form

    W(p,R) = −B^−1 ∫ h(H(p,R)) dR + C_0(p),

integrating polynomially in the R variable. Then J_(z,u)(p,W)=h(z). Conversely every mate with that given h satisfies this form by integration at fixed p. With the descent result this proves the full x-only image of Riemann's composite-power subfamily is A'(x)C[A(x)], and all mates are precisely the displayed polynomial primitive plus arbitrary C_0(P). The sharp min degree d−1 follows instantly. No normal-monomial cancellation analysis required. The same argument for F(z,u)=u^r+z gives the full sharp nodal example above.

## 4. Exact checks and three archive bridges

Finite-field polynomial replay tested 384 explicit h(z)=z^j transfer primitives in the composite-power chart (degrees m,k≤3,mk≥2; d≤4; B=1,2,3; j≤3 modulo1009) and 25 sharp nodal families (degrees r and d between2 and6). These are exact polynomial identities over the field, supporting the characteristic-zero algebraic proofs; no high-degree search is claimed complete in finite characteristic.

Three source-atlas routes:
- [Field-descent normalization of a marked pivot](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/field-descent-normalization-of-a-marked-pivot.md) separates actual marked coefficient relations from rank; here coefficient descent literally forces a primitive into the original algebra.
- [Pure-power moving-chart ramification image](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pure-power-moving-chart-exact-ramification-image.md) supplies an older exact image ladder. Our coefficient-algebra argument works beyond a common single parameter; the transfer then recovers the monic one-parameter case cleanly.
- [Primitive polynomial jet collision versus area](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/primitive-polynomial-jet-denominator-collision-versus-area.md) distinguishes equality of actual jet images from determinant counts. Here several distinct named x points give integral constraints even when all tangent directions locally pass.

The analogy to structural information and prior shtuka work is the preservation of all coefficient fibers and nonreduced marks. None of these prove absolute shtuka existence or the unrestricted Jacobian conjecture.

## Replay (JavaScript)

```js
const mod=p=>((p%1009)+1009)%1009;
function inv(a){let r=1,n=1007;for(a=mod(a);n;n>>=1,a=a*a%1009)if(n&1)r=r*a%1009;return r}
function add(a,b,c=1){let z=new Map(a);for(let [k,v] of b){let w=mod((z.get(k)||0)+c*v);if(w)z.set(k,w);else z.delete(k)}return z}
const K=256,V=(i,j)=>i*K+j;
const mono=(i,j,c=1)=>new Map([[V(i,j),mod(c)]]);
function mul(a,b){let z=new Map;for(let [i,u] of a)for(let[j,v]of b){let k=i+j,w=mod((z.get(k)||0)+u*v);if(w)z.set(k,w);else z.delete(k)}return z}
function pow(a,n){let z=mono(0,0);while(n){if(n&1)z=mul(z,a);n>>=1;if(n)a=mul(a,a)}return z}
function der(a,axis){let z=new Map;for(let [k,c]of a){let n=axis===0?Math.floor(k/K):k%K;if(n)z.set(k-(axis===0?K:1),mod(n*c))}return z}
function jac(a,b){return add(mul(der(a,0),der(b,1)),mul(der(a,1),der(b,0)),-1)}
function integR(a){let z=new Map;for(let[k,c]of a){let j=k%K;if(j+1>=1009)throw Error("char");z.set(k+1,mod(c*inv(j+1)))}return z}
function subst(a,p,r){let z=new Map,Ps=[mono(0,0)],Rs=[mono(0,0)];for(let[k,c]of a){let i=Math.floor(k/K),j=k%K;while(i>=Ps.length)Ps.push(mul(Ps.at(-1),p));while(j>=Rs.length)Rs.push(mul(Rs.at(-1),r));z=add(z,mul(Ps[i],Rs[j]),c)}return z;}
function eq(a,b){return add(a,b,-1).size===0}
function run(){let count=0,sharp=0;
for(let m=1;m<=3;m++)for(let k=1;k<=3;k++)if(m*k>=2)for(let d=1;d<=4;d++)for(let B of [1,2,3])for(let h=0;h<=3;h++){let X=mono(1,0),u=mono(0,1),A=add(mono(d,0),mono(0,0,2)),R=add(pow(u,m),A),P=add(add(pow(R,k),u,B),mono(0,0,5));let H=add(u,pow(add(add(X,pow(u,k),-1),mono(0,0,5),-1),m),-mod(inv(B)**m));let q=subst(integR(pow(H,h)),P,R);let target=mul(der(A,0),pow(A,h));if(!eq(jac(P,q),add(new Map,target,-B)))throw Error([m,k,d,B,h]);count++;}
for(let d=2;d<=6;d++)for(let nodes=2;nodes<=6;nodes++){let X=mono(1,0),u=mono(0,1),H=mono(0,0);for(let j=1;j<=nodes;j++)H=mul(H,add(X,mono(0,0,j),-1));let R=add(u,mul(X,H)),P=add(pow(R,d),H);if(!eq(jac(P,R),der(H,0)))throw Error("sharp");sharp++;}
return{count,sharp}}

console.log(run());
```

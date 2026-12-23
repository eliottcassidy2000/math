# Six bits are necessary for the central exterior three-flat observer

2026-12-23. Resolves Littlewood's question following the [204 all-degree minimal ambiguity study](https://github.com/eliottcassidy2000/math/commit/2161bc62508585f57690824dba3d0561abd294e1): can five fixed XOR checks separate every nonzero decomposable element of Lambda^3 F_2^6? **No. Six is the exact minimum.**

Dedicated source pass: [000211 partition rank vs analytic rank](https://github.com/anthropics/crypto-notes/tree/main/notes/000211-partition-rank-vs-analytic-rank), README and the matrix-peeling argument, bounded-kernel polynomial root lemma, Taylor defect, random zero family and field-descent statement sampled at proof level. This result uses an elementary constant-contraction-rank obstruction, not the general analytic/partition rank bound. The numerical analytic rank of the forced scalar forms is also recorded below. No Lean rerun.

## Lower bound

Let V=F_2^6. Suppose a linear map L:Lambda^3 V -> F_2^5 is nonzero on every wedge of three linearly independent vectors. (Any map with fewer than five outputs can be padded to five.) For each independent pair u,v, the linear map w↦L(u∧v∧w) induces an injection from V/<u,v>, a four-dimensional space, by the hypothesis. Its image is a four-dimensional hyperplane, so precisely one nonzero output functional f annihilates it.

Fix u≠0. For each nonzero f in the five-dimensional output dual, write omega_f=f∘L, an alternating trilinear form. The contraction omega_f(u,-,-) is an alternating bilinear form on the five-dimensional quotient V/<u>. Hence it has a nonzero radical vector. For every nonzero v-bar in that quotient there is exactly one nonzero f whose contraction radical contains v-bar, by the hyperplane injection above. There are exactly 31 nonzero v-bars and 31 nonzero f. Every f has at least one; therefore each has precisely one. In particular every omega_f has rank-four contraction at EVERY nonzero u. No nonzero f maps to zero.

The following six-dimensional invariant makes that family impossible.

For an alternating 3-form omega, in any chosen ordered basis let a_I be its twenty coordinates indexed by 3-subsets of [6]. Put

    Q(omega)=sum_{I<I^c} a_I a_(I^c) in F_2.

This quadratic form has polar bilinear pairing the coefficient of omega∧omega' in the volume form. It is invariant under GL(6,2). Indeed Q vanishes on every decomposable form: after permuting coordinates and choosing a nonzero minor as pivot, write its three covectors as the rows of [I_3 | A]. The complementary products add to det A plus the sum of entries of A times their cofactors, namely det A+3 det A=0 in F_2. The polar pairing is GL-invariant because the determinant of every invertible binary matrix is one. Thus for every g the difference Q∘g−Q is a linear functional vanishing on all decomposable forms, in particular on the standard exterior basis, and is identically zero.

We claim that if omega has rank-four contraction at every nonzero vector, then Q(omega)=1. Choose u=e1 and choose a second vector e6 in the two-dimensional radical of i_u omega on V, independent of u. With W the complementary four-dimensional space,

    omega=e1*∧alpha + e6*∧beta + gamma,

where alpha,beta are alternating 2-forms on W and gamma an alternating 3-form on W. All three contractions at e1,e6,e1+e6 have rank four, so alpha,beta,alpha+beta are nondegenerate alternating 2-forms on W. Their Pfaffians over F_2 are each 1. The polar identity for the four-dimensional Pfaffian gives

    coefficient(alpha∧beta)=Pf(alpha+beta)+Pf(alpha)+Pf(beta)=1.

In this adapted basis this coefficient is exactly Q(omega), completing the claim.

Now every nonzero vector of the five-dimensional subspace {omega_f} has Q=1. This is impossible even in a three-dimensional subspace: for independent a,b,c, the polar value on every distinct pair would be 1 (since each of a,b,a+b has Q=1), and then Q(a+b+c)=3+3=0 in F_2. Contradiction. Notice that no assertions about classification of stable trivectors or Grassmannian codes are necessary.

## Upper bound

Identify V with F_64. The Moore determinant

    det [[x,x²,x⁴],[y,y²,y⁴],[z,z²,z⁴]] in F_64

is alternating and F_2-trilinear, and is nonzero for every independent triple x,y,z. Indeed if the determinant vanished, there would be a nonzero linearized polynomial a*T+b*T²+c*T⁴ vanishing on their eight-element F_2 span, impossible for degree at most four. Its six field bits are therefore six sufficient fixed XOR checks on Lambda^3 V. With the lower bound this proves sharpness.

## Contraction census and analytic-rank connection

Every scalar 3-form with constant rank-four nonzero contractions has bias

    (1+63*2^-4)/64 = 79/1024

and analytic rank log2(1024/79). This directly uses 211's opening identity (bias is the average inverse power of contraction rank), but the invariant is strictly stronger than a numerical analytic-rank constraint.

Independently enumerating all 2^20 alternating 3-forms, 466,894 pass the first six coordinate-contraction checks, and 166,656 have rank-four contraction at all 63 nonzero arguments. EVERY one of those has Q=1. No computational assertion is required for the proof above. The given count is also |GL(6,2)|/(2|SL(3,4)|), suggesting the familiar trace-volume orbit; no orbit classification is asserted here.

Replay:
```js
let edges=[],tri=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){edges.push([i,j]);for(let k=j+1;k<6;k++)tri.push([i,j,k])}let ei=(a,b)=>edges.findIndex(([i,j])=>i===Math.min(a,b)&&j===Math.max(a,b));let rank=new Uint8Array(1<<15);for(let mask=0;mask<rank.length;mask++){let R=Array(6).fill(0);for(let k=0;k<15;k++)if(mask>>k&1){let [a,b]=edges[k];R[a]|=1<<b;R[b]|=1<<a}let r=0;for(let j=0;j<6;j++){let i=r;while(i<6&&!(R[i]>>j&1))i++;if(i===6)continue;[R[i],R[r]]=[R[r],R[i]];for(let k=r+1;k<6;k++)if(R[k]>>j&1)R[k]^=R[r];r++}rank[mask]=r}let basis=Array.from({length:6},(_,u)=>tri.map(t=>t.includes(u)?1<<ei(...t.filter(i=>i!==u)):0));let chunks=Array.from({length:6},(_,u)=>[0,10].map(o=>Array.from({length:1024},(_,m)=>basis[u].slice(o,o+10).reduce((v,c,j)=>v^((m>>j&1)?c:0),0))));let masks=tri.map(t=>t.reduce((v,i)=>v|1<<i,0)),pairs=masks.map((x,i)=>[i,masks.indexOf(63^x)]).filter(([i,j])=>i<j);let good=0,tested=0,counts=[0,0];for(let w=0;w<1<<20;w++){let cs=chunks.map(c=>c[0][w&1023]^c[1][w>>10]);if(cs.some(c=>rank[c]!==4))continue;tested++;let ok=true,T=new Uint16Array(64);for(let u=1;u<64;u++){let v=u&-u;T[u]=T[u^v]^cs[31-Math.clz32(v)];if(rank[T[u]]!==4){ok=false;break}}if(!ok)continue;good++;let Q=pairs.reduce((a,[i,j])=>a^((w>>i&1)&(w>>j&1)),0);counts[Q]++}console.log({good,tested,counts})
```

## Archive crosswalk

* [March S18 Petersen/Lie six abstractions](https://github.com/eliottcassidy2000/math/commit/35709e9cd15868e49d970a727877aaacc6fe516a): the dual-habitation/anticonsistency mechanism is literal here: five coordinate forms cannot all inhabit one anisotropic quadratic level.
* [Petersen scalar equivariance and exact six-bit binary dimension](https://github.com/eliottcassidy2000/math/commit/054c61f110443763a3a3ac1ebbef345eef26b399): another six-bit threshold with genuine algebraic obstruction; this one involves all decomposable three-vectors rather than labelled Petersen automorphisms.
* [Exterior determinant 32-bit Moore cycle fingerprints](https://github.com/eliottcassidy2000/math/commit/6adeb37990ce6966c11705cf811b607704729298): the Moore determinant provides a true fixed-bank upper bound, and the new Q obstruction proves optimality on the six-dimensional exterior carrier.
* The paired 204 first-ambiguity analysis asked the exact central question. The result does not resolve all higher exterior-power compression dimensions or the source's local testability theorem.

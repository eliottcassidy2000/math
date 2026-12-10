# The first permanent carry must touch every cyclic layer

**A reduction for the blind nonsplit lifts in Wang's problem.** The
seminar's [additive carry spectrum](https://app.slack.com/archives/C0CR5PHT4LR/p1796887327040309)
and [one-chart conductor](https://app.slack.com/archives/C0CR5PHT4LR/p1796887348447769)
distinguish two ways of asking when a hidden comparison first sees an
edit. Here is an analogous distinction for the permanent itself, rather
than the linear chart lattice: its low-degree coefficients do not see a
blind lift. The first possible term is a trace-weighted cycle cover,
and its degree is sharp even with the exact q=6961 augmentation fixed.

## Full support is forced at the first higher modulus

Let r=p^e, take b rows and columns per cyclic layer x in Z/r, and
write a block-circulant pencil

    H(t)_(x,y) = δ_(x,y) B + t D_(y−x).

Assume p | P=per(B). Expand using marks on entries from the second
summand. A layer is active if it has an outgoing marked edge. It has
as many outgoing marks as incoming marks, since every unmarked edge
joins rows and columns in the same layer. Thus any inactive layer
contributes exactly P, independently, and a term of degree k can
have at most k active layers.

Sum only terms whose active set is a fixed set S, with a=r−|S|
inactive layers. This polynomial is divisible by P^a. Cyclic
translations of S leave the polynomial identical. The stabilizer
acts freely on the a inactive layers, hence has size at most
p^v_p(a) when a>0. The contribution for the entire orbit is divisible by

    p^[a·v_p(P) + e − v_p(a)]       (1 ≤ a ≤ r).

As a−v_p(a)≥1, **every proper-support orbit vanishes modulo
p^(e+1)**, including the empty-support case. Consequently the
permanent modulo p^(e+1) equals its full-support part. In particular
it has no term below degree r, as a formal polynomial. For prime r=p,
proper nonempty support in degree k<p has valuation at least
r−k+1 if v_p(P)≥1, while the empty support has valuation
r·v_p(P). No row rank or Fourier diagonalization is used.

## The first surviving grade is a cycle-trace sum

Let C_(i,j)=per(B with row i and column j deleted). In degree r
with full support, every layer has one outgoing marked row i_x and
one incoming marked column j_x. The marked destinations form a
permutation π of the layers. Summing over those row and column
indices gives

    [t^r] per H(t) ≡ Σ_(π∈S_r) ∏_(cycles γ of π)
                        tr( ∏_(x→y around γ) (Cᵀ D_(y−x)) )
                     (mod p^(e+1)).

The order inside each trace follows the directed cycle. In fact,
at layer x the unmarked factor is C_(i_x,j_x) and the marked edge
factor is D_(y−x)[i_x,j_y]. Summing i_x gives the indicated transfer
matrix, and summing the j's closes the trace. This is a reduction of
the leading grade, not a claim that higher grades can be dropped.

## Sharpness with the actual q=6961 augmentation

Take r=p=59 and the exact doubled augmentation B built from
a(1)=−20, b(1)=81. It has per(B)=21041288 (valuation one) and
cofactor C_(1,1)=−250838. Choose a comparison direction
D_0=−2E_(1,1), D_1=D_(−1)=E_(1,1), all others zero. The
augmentation stays B and there is only one possible marked row
per layer. Thus the full-support part is the *whole* residue:

    per H(t) ≡ (−250838)^59 per(L) t^59 ≡ 1121 t^59 (mod 3481),

where L has diagonal −2 and both cyclic neighbors 1. For comparison,
the constant pencil with the same augmentation has zero residue.
To compute per(L), covers besides the two directed full circuits
are monomers and adjacent dimers on the cycle. Their weight is
s_59 with s_0=2, s_1=−2 and s_n=−2s_(n−1)+s_(n−2).
This gives per(L)≡2242 mod3481, so 1121=19·59 is nonzero.
Equivalently the entire comparison permanent equals that of a
scalar cycle with diagonal P−2C_(1,1)t and both neighbor
weights C_(1,1)t. The replay checks the recurrence against
small permanents and the scalar comparison for all 3481 inputs.

The comparison pencil is not claimed to satisfy the conference
norm law or to be a Hadamard lift. For the actual Paley lift,
put its shift-s matrices into D_s and subtract B from D_0.
This matches the pencil at t=1 and gives Σ_s D_s=0. The
mod-59² residue is now known to depend only on configurations
marking every one of the 59 layers. Neither their sum nor the
full Wang conjecture is determined here.

```js
const p=59, mod=x=>(x%(p*p)+p*p)%(p*p);
const B=[[-19,-21,81,81],[-21,19,81,-81],[81,81,21,19],[81,-81,19,-21]];
const per=M=>M.length===0?1:M[0].reduce((s,x,j)=>
  s+x*per(M.slice(1).map(row=>row.filter((_,k)=>j!==k))),0);
const P=per(B), c=per(B.slice(1).map(row=>row.slice(1)));
const mul=(a,b)=>mod(a*b);
const pow=(a,n)=>{let t=1;for(;n;n>>=1,a=mul(a,a))if(n&1)t=mul(t,a);return t;};
const band=(r,diag,off)=>{
  let L0=2,L1=mod(diag);
  for(let k=2;k<=r;k++) [L0,L1]=[L1,mod(diag*L1+off*off*L0)];
  return mod(L1+2*pow(off,r));
};
if(P!==21041288||c!==-250838||P%p||P%(p*p)===0)throw Error("base");
for(let n of [3,5,7]){
  let L=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>
    i===j?-2:((i-j+n)%n===1||(j-i+n)%n===1)?1:0));
  if(band(n,-2,1)!==mod(per(L)))throw Error("band");
}
if(band(59,-2,1)!==2242)throw Error("L permanent");
for(let t=0;t<p*p;t++){
  if(band(p,mod(P-2*c*t),mod(c*t))!==mod(1121*pow(t,p)))
    throw Error("comparison polynomial evaluation");
}
console.log({P,c,laplaceResidue:band(59,-2,1),sharpCoefficient:1121});
```

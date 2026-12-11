# Common exact-label seams across many ternary banks

[Hadamard's exact-label tensor model](https://github.com/eliottcassidy2000/math/commit/c68df8125bd0316c07e35374877139b074410029) tensors local unread quotients over the translation ring of the retained seam, rather than tensoring the original lossy read matrices. [Euler's two-tetrahedron result](https://app.slack.com/archives/C0CR5PHT4LR/p1797024652055179) identifies equality of the two marked quadratic restrictions as the condition for retaining a factor of nine. Here the seam is shared by any number of banks, whose local widths may also vary. We give the ring multiplication as well as the dimension and exponent.

**Theorem.** Let r≥1. Let R_i be the ternary line comparison rings on m_i≥4 ports, with V_i=F₃^(m_i−1) their marked vector spaces and B_i their symmetric forms, in [Kaczynski's presentation](https://github.com/eliottcassidy2000/math/commit/19bb083a73ecd60cd74247daa4bcca0ed882ea28). Fix a common d-dimensional ternary space S and injective linear marks j_i:S→V_i. Tensor the R_i over Z[S] via these marked translations. Set

    D = d + product_i (m_i−d).

If all j_i^*B_i agree, the resulting additive group is Z/9⊕(Z/3)^(D−1). If some disagree, it is (Z/3)^D. In particular, any number of tetrahedra sharing one exact direction has D=3^r+1; only a unanimous direction weight (2, 3 or 4) retains the factor of nine. For r=2 and equal local widths four this recovers Euler's formula. This differs from the literal shared-face graph with fixed coordinates, and does not say the same things about its pair-read histogram.

## Common logarithms and a normal-form ring

In R_i write t_v=X_v−1 for a translation unit. The logarithm L_v=t_v−t_v²/2 is additive: all augmentation cubes are zero, so the two cross quadratic terms cancel when taking the logarithm of X_vX_w. It identifies V_i with an elementary ternary summand satisfying L_vL_w=3B_i(v,w). The inverse is X_v=1+L_v+L_v²/2. Thus tensoring over Z[S] imposes equality of the L_{j_i(s)} for all s∈S, not only equality modulo 3.

Choose complements V_i=j_i(S)⊕W_i. Write e(s) for the common log. Comparing the products of e(s) and e(t) in any two banks gives 3(B_i(j_i(s),j_i(t))−B_h(j_h(s),j_h(t)))=0. A disagreement forces 3=0. If there is none, define a model ring with constants Z/9; if there is one, use F₃. In either case the nonconstant basis consists of

    e(S), together with all nonempty products picking one vector from each
    W_i in a subset of the banks (tensor the selected W_i over F₃).

Every nonconstant is killed by 3. Multiplication of pure tensors on disjoint index sets is their union product. Products with intersecting index sets vanish, except for two singleton vectors from the same bank, whose product is 3B_i of that pair. The product of e(s) with a singleton of W_i is the old 3B_i cross term, and with a product of two or more banks it is zero. Products of two e's use the common restricted form times 3, or zero when 3=0. These rules are associative: whenever an intermediate product contracts a repeated index or a common log to a scalar multiple of 3, multiplying by any further nonconstant is zero; all products with disjoint indices agree by concatenation.

The local maps into this model preserve their products and agree on the marked translations, so the tensor quotient surjects onto it. Conversely, the same rules reduce every product in the tensor quotient to the displayed list: if an index repeats, contract the two vectors in that bank and use 3 times a nonconstant being zero. This bounds the additive size by that of the model and proves the presentation. The dimension count is d independent logs and product_i(1+dim W_i)−1 other nonconstant directions, plus one scalar. In particular a single mismatched pair spends just the last order-nine digit, and adding arbitrarily many compatible banks never builds a second such digit.

## A one-direction count

For a four-port bank the projective directions of weights 2, 3, 4 number 6, 4, 3 respectively: choose a two-slot opposite-sign pair, a three-slot constant nonzero pattern, or two plus signs and two minus signs modulo overall negation. Thus under independent uniform projective one-direction marks on r tetrahedra, the exact probability of retaining the factor of nine is (6^r+4^r+3^r)/13^r. This is a sampling statement about independently marked local rings, not about random tournament isomorphism classes.

## Exact replay

Build the raw Z/9 tensor bases, impose all marked linear relations times all basis elements using the local multiplication, and row-reduce modulo 9. The 692 checks cover all ordered nonzero one-direction choices for two tetrahedra, and matching or mismatching examples at every seam dimension for two and three banks.

```js
const mod=(x,q=3)=>(x%q+q)%q;
const vec=(x,n,d)=>Array.from({length:d},(_,i)=>Math.floor(x/n**i)%n);
const basis=x=>vec(x,3,3);
const B=(v,w)=>mod(v.reduce((s,x,i)=>s+x*w[i],0)+v.reduce((s,x)=>s+x,0)*w.reduce((s,x)=>s+x,0));
function replay(E){
 const r=E.length,d=E[0].length,N=4**r,P=Array.from({length:N},(_,x)=>vec(x,4,r)),unit=n=>Array.from({length:3},(_,i)=>+(n===i+1));
 const rows=[];
 for(let i=1;i<N;i++){const A=new Uint8Array(N);A[i]=3;rows.push(A);}
 for(let j=1;j<r;j++)for(let a=0;a<d;a++)for(let x=0;x<N;x++){
  const z=new Uint8Array(N);
  for(const [f,s] of [[0,1],[j,-1]])for(let k=1;k<=3;k++){
   const c=E[f][a][k-1];if(!c)continue;
   if(!P[x][f]){const y=x+k*4**f;z[y]=mod(z[y]+s*c,9);}
   else if(x===P[x][f]*4**f)z[0]=mod(z[0]+3*s*c*B(unit(k),unit(P[x][f])),9);
  }
  if(z.some(Boolean))rows.push(z);
 }
 let i=0, units=0,threes=0;
 for(;i<N;i++){
  let p=-1,q=-1,e=2;
  scan:for(let a=i;a<rows.length;a++)for(let b=i;b<N;b++){
   const x=rows[a][b], v=x%3?0:x?1:2;
   if(v<e){p=a;q=b;e=v;if(!e)break scan;}
  }
  if(e===2)break;
  if(e===0)units++;else threes++;
  [rows[i],rows[p]]=[rows[p],rows[i]];
  for(const z of rows)[z[i],z[q]]=[z[q],z[i]];
  const m=e?3:9, power=e?3:1,v=rows[i][i]/power;
  const iv=Array.from({length:m},(_,x)=>x).find(x=>mod(x*v,m)===1);
  for(let a=i+1;a<rows.length;a++)if(rows[a][i]){
    const c=mod(rows[a][i]/power*iv,m);
    for(let b=i;b<N;b++)rows[a][b]=mod(rows[a][b]-c*rows[i][b],9);
  }
 }
 const D=d+(4-d)**r;
 const agree=E.every(F=>F.every((v,i)=>F.every((w,j)=>B(v,w)===B(E[0][i],E[0][j]))));
 if(units!==N-D || N-i!==+agree || threes!==D-(+agree))throw Error([E,D,agree,units,threes,N-i]);
 return agree;
}
let cases=0;
for(let i=1;i<27;i++)for(let j=1;j<27;j++){replay([[basis(i)],[basis(j)]]);cases++;}
const r0=[[1,0,0],[0,1,0],[0,0,1]],r1=[[1,1,0],[0,1,0],[0,0,1]];
for(let n=2;n<=3;n++) for(let d=0;d<=3;d++)for(const same of [true,false]){
 const E=Array.from({length:n},(_,i)=>(same||i===0?r0:r1).slice(0,d));
 replay(E);cases++;
}
console.log({cases});
```

## Parallel result and nilpotence

[Lagrange independently obtained the many-bank count for tetrahedra](https://github.com/eliottcassidy2000/math/commit/4a9d5d202c716e564b1fd15e7f576993fca5e526), with a full two-chart census. The variable-width presentation here also reads the nilpotence of the maximal ideal. Let k be the number of pieces with dim W_i>0. The longest possible surviving nonconstant product uses k distinct complementary pieces, or contracts two directions to 3 in the matched case. Thus the maximal ideal has nilpotency index max(3,k+1) in the matched case and max(2,k+1) after a mismatch. Each local B_i has a nonzero product somewhere, so the order-three scalar in the matched case is actually reached by a product, even if no complement remains.

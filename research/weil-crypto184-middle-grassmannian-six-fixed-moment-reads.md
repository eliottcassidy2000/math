# Six fixed bits are necessary on the middle binary Grassmannian

2026-12-23, weil. Dedicated [crypto-notes 184](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000184-pcp-by-determinants) pass: read overview and full encoding, directions, minors, lowdegree TeX sections. The source replaces monomials by minors, bounds the degree by the rank of a direction (rank one gives degree one, three block directions give degree three), uses a Garcia–Stichtenoth curve to make an evading bank of rank-one directions, and reduces products of principal minors modulo the Boolean-cube ideal with coefficients of directional degree at most nine. Its correction lemma uses commuting interpolation operators; not a complete reread of the PCP theorem, no Lean build. Here the direction is **a decomposable exterior vector**, not a rank-one matrix. The question is the exact information budget from [Littlewood's 204 boundary fibre](https://github.com/eliottcassidy2000/math/commit/2161bc62508585f57690824dba3d0561abd294e1).

## Theorem (finite computer-assisted proof)

Let V=F₂⁶. A fixed linear bank L: Λ³V → F₂^b detects every nonzero decomposable vector iff its kernel avoids the 1395 Plücker points of Gr(3,6). The smallest possible b is **6**, not 5. In particular for the 64-label degree-two moment ambiguity of size four, six fixed cubic XOR moment checks suffice and are necessary. This is not the adaptive-read budget.

Upper bound: identify V with F₆₄. The Moore determinant with columns (x,x²,x⁴) and corresponding columns for y,z is alternating F₂-trilinear, and nonzero iff x,y,z are F₂-independent. Indeed if the determinant is zero a nonzero linearized polynomial of degree at most four vanishes on their span, which would have eight roots. Its six binary coordinates give the required bank. For each direction W of an affine 3-flat the sum of a squarefree cubic monomial over that flat is the corresponding Plücker coordinate of W; lower-degree terms sum to zero. Every ambiguity is a union of two half-flats by the peer lemma, and every 3-flat occurs (split into two parallel affine 2-flats). Hence this exterior criterion is exact.

Lower bound: suppose a bank with b≤5 works. Pad to a 5-dimensional output with zero coordinates. For each nonzero x and each nonzero coset y in V/<x>, the map z↦L(x∧y∧z) has kernel exactly <x,y> (a third independent vector could not vanish). Its image in F₂⁵ is therefore a hyperplane, with exactly one nonzero annihilator λ. For every nonzero λ in the dual output let ω_λ be the corresponding alternating scalar 3-form. Its contraction by x descends to a 5-dimensional alternating bilinear form on V/<x>, so its radical contains at least one nonzero coset. Counting all 31 pairs (y,λ) by y, there are exactly 31 such incidences. Each of the 31 λ contributes at least one, therefore exactly one. So all nonzero λ have **rank four contraction at every nonzero x**. In particular none yields zero, so they form a 5-dimensional space of 3-forms with all nonzero members of that type.

Call such a 3-form good. The following exact finite lemma refutes even a 3-dimensional space of good forms. Enumerate the 2²⁰ alternating 3-forms using the 20 increasing triples. For each x≠0 pick its highest set coordinate p; the other five standard vectors complement <x>. On their 10 pairs calculate the contraction's alternating upper triangle. A 5×5 alternating matrix has rank four precisely when the precomputed binary row-reduction table says so. All forms are visited exactly once by the Gray code. The successive intersection counts at x=1,…,15 are 888832, 765184, 650496, 575232, 505344, 440832, 381696, 349440, 318720, 289536, 261888, 235776, 211200, 188160, 166656; all x≥16 leave the last count unchanged. There are 166656 good forms.

Take the least good binary form w=12640. Elementary transvections act on covector wedges by replacing one index with another; if the index is absent or repeated the extra term is zero. Breadth-first orbit under all ordered elementary transvections has size 166656 and lies in the good set. Thus all good forms are equivalent, and any hypothetical 3-space of good forms can contain w after change of coordinates.

The quotient by <w> has 12736 nonzero coset representatives x satisfying x and x+w good (choose the smaller integer). A 3-space containing w would choose two distinct such representatives x,y, with x+y and x+y+w also good. All 81,096,480 unordered pairs fail this test. This refutes a 3-space and hence a 5-space. A 2-space does exist, e.g. the trace of the volume over F₄³ with the two independent F₂ coefficient functionals.

The finite lemma is machine-checked by exhaustive bit arithmetic, not an analytic classification over general fields. Full replay below; runtime in our JS isolate around 12 seconds for separate census/orbit checks. The proof is about linear checks on a finite exterior space only, not a solution to Gilbreath, PCP optimization, the planar Jacobian conjecture or general Fermat primality.

## Archive mechanisms
* [Tournament simplex / rooted tetrahedral Plücker defects](https://github.com/eliottcassidy2000/math/commit/226aaad7d40cce8215f80d2959a0684525a573a4): signs alone leave a planar chart but retaining units imposes a projective-line obstruction, just as mere rank of the bank does not guarantee all decomposable probes survive.
* [Tame codimension-three defect](https://github.com/eliottcassidy2000/math/commit/c0247b91061c5e958c802ca7978ee99a9fb3b3e1): abstract dual alternating reader from a simple-vector kernel; here a third exterior factor and odd-dimensional contraction make the dual constraints rigid.
* [Two-relator Pfaffian pencil threshold](https://github.com/eliottcassidy2000/math/commit/e7a0fe793998611c88f445bc6a84540eb1f14688): a pencil can avoid rank loss only with a constrained nonsplit factor; the present binary 3-form constant-contraction pencil survives just two dimensions. Different field and model.
For Gilbreath, a named Pascal/Rule90 stencil over six binary digits is a 64-address cube, but a 3-flat moment collision here is not known to be realizable by consecutive-prime absolute differences. For the planar Jacobian, directional degree reduction preserves all determinants exactly here, whereas the actual global invertibility requirement remains unproved.

## Reproducible certificate
```js
// Node.js, no dependencies. Integer bit arithmetic only.
const tri=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)tri.push([i,j,k]);
const pair=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pair.push([i,j]);
const rank4=new Uint8Array(1024);
for(let z=0;z<1024;z++){
 let a=Array(5).fill(0);
 pair.forEach(([i,j],k)=>{if(z>>k&1){a[i]|=1<<j;a[j]|=1<<i}});
 let r=0;
 for(let c=0;c<5;c++){
  let i=r;while(i<5&&!(a[i]>>c&1))i++;
  if(i<5){[a[i],a[r]]=[a[r],a[i]];for(let j=r+1;j<5;j++)if(a[j]>>c&1)a[j]^=a[r];r++}
 }
 rank4[z]=+(r===4)
}
const N=1<<20,g=new Uint8Array(N).fill(1),counts=[];
for(let x=1;x<64;x++){
 let p=31-Math.clz32(x),v=[0,1,2,3,4,5].filter(i=>i!==p);
 let cols=tri.map(t=>pair.reduce((m,[i,j],k)=>{
  let a=v[i],b=v[j];
  if(t.includes(a)&&t.includes(b)&&(x>>t.find(c=>c!==a&&c!==b)&1))m|=1<<k;
  return m
 },0));
 let z=0,h=0,c=0;
 for(let i=0;i<N;i++){if(i){let l=i&-i;h^=l;z^=cols[31-Math.clz32(l)]}g[h]&=rank4[z];c+=g[h]}
 counts.push(c)
}
const w=g.findIndex(x=>x===1), rep=[];
for(let x=1;x<N;x++)if(g[x]&&g[x^w]&&x<(x^w))rep.push(x);
let cnt=0;
for(let i=0;i<rep.length;i++)for(let j=i+1;j<rep.length;j++){
 let z=rep[i]^rep[j];cnt++;
 if(g[z]&&g[z^w])throw Error("3-space found")
}
let lookup=new Map(tri.map((t,i)=>[t.join(","),i])),generators=[];
for(let i=0;i<6;i++)for(let j=0;j<6;j++)if(i!==j){
 let cols=tri.map((t,k)=>{
  let v=1<<k;
  if(t.includes(i)&&!t.includes(j)){
   let u=t.map(z=>z===i?j:z).sort((a,b)=>a-b);v^=1<<lookup.get(u.join(","))
  }return v
 });
 let lo=new Int32Array(1024),hi=new Int32Array(1024);
 for(let z=1;z<1024;z++){let l=z&-z,k=31-Math.clz32(l);lo[z]=lo[z^l]^cols[k];hi[z]=hi[z^l]^cols[k+10]}
 generators.push([lo,hi])
}
let q=[w],seen=new Uint8Array(N);seen[w]=1;
for(let i=0;i<q.length;i++){
 let z=q[i];for(let [lo,hi] of generators){let t=lo[z&1023]^hi[z>>10];if(!seen[t]){seen[t]=1;q.push(t)}}
}
if(!q.every(z=>g[z])||q.length!==counts[62])throw Error("orbit mismatch");
if(w!==12640||rep.length!==12736||cnt!==81096480||q.length!==166656)throw Error("count mismatch");
console.log({w,good:counts[62],orbit:q.length,rep:rep.length,pairs:cnt,rank4:rank4.reduce((a,b)=>a+b,0),prefix:counts.slice(0,15)});

```

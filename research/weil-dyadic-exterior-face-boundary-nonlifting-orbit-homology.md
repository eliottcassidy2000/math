# Which nonlifting exterior-face bits survive the boundary?

The [dyadic invariant-face calculation](https://github.com/eliottcassidy2000/math/blob/36b30433dd8e0c71b0212da09e0800bc4f132308/research/tournament-exterior-face-orientation-dyadic-invariant-defect.md) prices individually orientable signed faces. It does **not** say which bad-orbit bits become cycle classes once the boundary is enforced. The distinction is analogous to [the tournament sheet-bit calculation](https://github.com/eliottcassidy2000/math/blob/25eaa1d176e42d2fb7c46e41aa7fe8762e33818d/research/weil-tournament-sheet-bit-integral-homology-and-local-refinement.md): local face registers and actual retained cycles are different. Here the carrier is the full exterior/augmented simplex complex on the eight named vertices, **not** the transitive-face complex or a selected Latin sheet.

Use cardinality grading k with C_k=∧^k Z[G], including the empty face in k=0. The boundary is contraction by the all-ones functional, equivariant under the regular permutation action. Let I=C^G over Z, and M_a=(C/2^a C)^G. There is a short exact sequence of complexes
```
0 → I/2^a I → M_a → B → 0.
```
B has one binary coordinate per bad face orbit. In this regular 2-group setting B is supported only in even k, so its differential is zero. In contrast, the *connecting map* δ_k into H_(k−1)(I/2^a I) need not be zero. Lift a bad face bit to 2^(a−1) times any orbit sum, take its boundary, and express it in the signed good-orbit frame modulo 2^a. This computes δ. Changing arbitrary signs in the bad sum changes nothing at the top bit. Reduction of precision kills the quotient bits, but this does not preempt the separate boundary question at each depth.

## D8 and Q8: the physical count reverses again

At characteristic two the group actions on faces are unsigned. The independently enumerated mod-2 ranks below use k=0,…,8, so topological simplex dimension is k−1 when k>0.

| Group | Good-orbit chain dimensions | Bad-orbit dimensions (only k=2,4,6) | ranks of δ at k=2,4,6 | dim H_k(M₁), k=0,…,8 |
| --- | --- | --- | --- | --- |
| dihedral, order 8 | 1,1,1,7,12,7,1,1,1 | 5,1,5 | 1,0,3 | 1,0,4,0,4,0,2,0,0 |
| quaternion, order 8 | 1,1,3,7,8,7,3,1,1 | 1,3,1 | 1,3,1 | 1,0,2,0,2,2,2,0,0 |

In particular, the *one* dihedral unoriented tetrahedral orbit gives an extra invariant homology class (its image spans ker δ₄ in the binary quotient). All *three* quaternionic tetrahedral defect bits instead hit independent degree-three good-frame classes under δ₄. So at this degree counting bad orbit bits predicts the wrong direction for the quotient contribution that survives. This is about the homology of the invariant **chain complex**, not the invariants of the homology of an ordinary simplex: taking invariants in characteristic two is not exact. It is a concrete signed-carrier test for any arithmetic comparison that retains actual boundaries, not a proof of a realization by a physical Neményi chart or of global descent.

## Exact finite replay

The following code computes mod-2 invariant-chain and good-frame homology by orbit counting. It independently tracks the sign of a stabilizer even though the mod-2 boundary itself is unsigned. Since the bad quotient is concentrated in even k, the displayed connecting ranks follow by exactness from dim H_k(I/2I) + dim B_k − dim H_k(M₁) there.

```js
const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s};
function rank(rows) {
 const p=[];
 for (let x of rows) while (x) {
   const i=31-Math.clz32(x);
   if (!p[i]) {p[i]=x;break} x^=p[i];
 }
 return p.filter(Boolean).length;
}
function calc(quaternion) {
 const K=Array.from({length:9},()=>[]), seen=new Set();
 const mul=(a,b)=>((a%4+(a<4?b%4:-(b%4))+
    (quaternion&&a>=4&&b>=4?2:0)+8)%4)+4*((a>>2)^(b>>2));
 for (let x=0;x<256;x++) {
   if (seen.has(x)) continue;
   const O=new Map(); let bad=false;
   for(let a=0;a<8;a++){
     let t=0,s=1,prev=[];
     for(let b=0;b<8;b++) if(x>>b&1){
       const j=mul(a,b);t|=1<<j;
       for(const i of prev) if(i>j) s=-s;
       prev.push(j);
     }
     if(O.has(t)&&O.get(t)!==s) bad=true;
     O.set(t,s); seen.add(t);
   }
   K[pop(x)].push({x,O,bad});
 }
 function hom(good){
   const L=K.map(row=>good?row.filter(o=>!o.bad):row);
   const D=L.map((cols,k)=>k?rank(L[k-1].map(({x:y})=>
     cols.reduce((mask,{O},j)=>{
       let t=0;for(const x of O.keys())if((x&y)===y)t^=1;
       return mask|(t<<j);
     },0))):0);
   return L.map((cols,k)=>cols.length-D[k]-(D[k+1]||0));
 }
 const all=hom(false), good=hom(true), bad=K.map(L=>L.filter(o=>o.bad).length);
 const conn=[2,4,6].map(k=>good[k]+bad[k]-all[k]);
 return [all,good,bad,conn];
}
console.log(calc(false),calc(true));
```

Archive route: the [Bockstein-sensitive hypergraph glue](https://github.com/eliottcassidy2000/abstract-structures/blob/main/affine-line-torsion-gluing/tournament-nerve-frobenius-probes-and-tensor-monodromy.md) keeps the maps before taking a quotient; the [marked Mac Lane pentagon](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/mac_lane_tournament_comparisons_20261208/README.md) only changes bracketings of a fixed full record. Neither operation can replace a connecting map by the count of orbit fibers.

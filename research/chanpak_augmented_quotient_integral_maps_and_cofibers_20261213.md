# The seven can live in a map, not either flag

For the four explicit augmented two-rotation boards, the [field homology table](chanpak_augmented_two_seven_flag_equivariant_homology_20261213.md) is now supplemented by **torsion-free integral endpoint homology**, the mod-seven Jordan blocks, and the **integral** Smith factors of the quotient map. The cofiber is that of the map from the whole transitive flag to its cell-orbit quotient under the seven-rotation. It is not a quotient tournament.

| Prime cofactor | Integral factors on H₂; H₃; H₄ (nonzero factors shown) | Reduced integral homology of the cofiber |
|---:|---|---|
| 9,777,541 | (1,1); (1,7); (7) | H₃ = Z⁶ ⊕ Z/7; H₄ = Z/7 |
| 11,532,043 | (); (1,1,1,1); () | H₄ = Z²⁴ |
| 11,559,307 | (); (); () | zero |
| 9,960,169 | (); (1); (7) | H₄ = Z/7 |

For 11,532,043 the cofiber is therefore a **wedge of 24 four-spheres**; for 11,559,307 it is contractible. For the first row this calculation does not assert a wedge decomposition. The last row agrees with the [independent Moore space calculation](https://github.com/eliottcassidy2000/math/commit/930f4b9db6940cece857efa3e5db3b8150929a48).

## Integral proof without Smith reduction on the orbit matrices

Write X for the flag and Y for its orbit space. Stabilizers fix their faces pointwise, since the directed linear order of a transitive simplex is rigid. Use that order for the orientation. The integral sum-of-lifts chain map tr sends an orbit cell to the sum of the seven translates of one representative, *with repetition for a fixed cell*. This is independent of the representative, commutes with the signed boundaries, and obeys π tr = 7 on chains and homology, where π is projection.

The signed boundary matrices upstairs reduce by unit column pivots (separate replay below). In particular their images are saturated, so all H(X;Z) are torsion-free. If a class in H(Y;Z) is torsion, its transfer vanishes upstairs and hence seven kills it. Consequently all torsion in Y would be seven-primary. The characteristic-two ranks give the free ranks; the matching characteristic-seven ranks in every degree exclude any seven-torsion by the universal coefficient theorem. This proves integral freeness without needing any unit-pivot assertion downstairs.

Since the cokernel of π is killed by seven, each nonzero integral Smith factor of π is 1 or 7, and π has full possible target rank over Q. Its rank modulo seven now determines exactly how many factors are 1. The characteristic-seven replay gives ranks (2,1,0), (0,4,0), (0,0,0), (0,1,0) in degrees (2,3,4) for the four rows. The cofiber groups follow from the long exact sequence, with any free kernel split off as an abelian group.

All these cofibers are simply connected. Base a quotient edge loop at a fixed spectator. Lift it edge by edge, translating each edge to match the preceding endpoint; it lifts closed because the basepoint fiber is a singleton. Thus π surjects on fundamental groups, and attaching the cone on X kills that image. In the second row the first nonzero homology is H₄ and is free, so Hurewicz yields a homology equivalence from a wedge of 24 four-spheres, and Whitehead makes it a homotopy equivalence. The acyclic simply connected cofiber in the third row is contractible by the same principle.

## What changes at the bad characteristic

Over F₇ the order-seven rotation has form I+N with N⁷=0. At 9,777,541 the degree-two Jordan sizes are **1,7** and the surviving higher groups are fixed. At 11,532,043 H₃ has four full size-seven blocks. At 9,960,169 both higher classes are fixed. In the first row the rank of transfer over F₇ is one in each of degrees 2,3,4; projection has ranks two, one, zero respectively. Fixedness of an upstairs class therefore does not decide whether it projects nontrivially in characteristic seven.

The first replay computes Jordan ranks as dim(B + Nᵏ Z) − dim(B) in each degree, with B cycles that are boundaries and Z all cycles. The second directly computes the ranks of the two chain maps on homology. The last independently checks integral unit pivots upstairs. The common face construction in each replay uses the explicit [witness coordinates](https://github.com/eliottcassidy2000/math/commit/22963670aca622c431ee6384925b962d947c7cbc), one board per row.

<details><summary>Jordan replay</summary>

```js

const specs=[
 [9777541,[1,2,3],[1,2,3],[0],0,false],
 [11532043,[1,2,4],[6,5,3],[0,1],1,false],
 [11559307,[1,2,3],[1,2,4],[0,1],1,false],
 [9960169,[1,2,3],[1,2,4],[0],1,true]];
function build(a,b,s,v,t){const A=Array(t?16:15).fill(0);const edge=(x,y)=>A[x]|=1<<y;
for(let i=0;i<7;i++)for(let j=0;j<7;j++){const d=(j-i+7)%7;if(a.includes(d))edge(i,j);if(b.includes(d))edge(i+7,j+7);if(s.includes(d))edge(i,j+7);else edge(j+7,i);}
for(let i=0;i<7;i++){if(v){edge(i+7,14);edge(14,i);}else{edge(i,14);edge(14,i+7);}}
if(t){edge(14,15);for(let i=0;i<14;i++)edge(15,i);}return A;}


const p=7;
const rho=m=>(m&~16383)|((m&63)<<1)|((m>>6)&1)|((m&8064)<<1)|((m>>6)&128);
const inv=[0,1,4,5,2,3,6];
const put=(R,j,z)=>{const v=((R.get(j)||0)+z)%7;if(v)R.set(j,v);else R.delete(j);};
const add=(R,V,a)=>{for(const [j,z] of V)put(R,j,a*z);};
const lead=R=>{let j=Infinity;for(const k of R.keys())j=Math.min(j,k);return j;};
function normal(R,B,V){while(R.size){
 const j=lead(R),v=R.get(j),x=B.get(j);
 if(x){add(R,x[0],7-v); if(V)add(V,x[1],7-v);}
 else {const f=inv[v];for(const [t,z] of R)R.set(t,z*f%7);if(V)for(const [t,z] of V)V.set(t,z*f%7);B.set(j,[R,V]);return true;}
}return false;}
function data(A){
 const n=A.length,L=[];
 for(let m=1;m<(1<<n);m++){let f=m,o=[];while(f){let a=0;for(let x=f;x;x&=x-1){const s=x&-x,j=31-Math.clz32(s);if((A[j]&(f^s))===(f^s)){a=s;break;}}if(!a)break;o.push(a);f^=a;}
  if(!f)(L[o.length-1]??=[]).push([m,o]);
 }
 const I=L.map(V=>new Map(V.map(([s],j)=>[s,j])));
 const T=L.map((V,i)=>V.map(([s])=>I[i].get(rho(s))));
 const D=L.map((V,i)=>V.map(([s,o])=>i?new Map(o.map((b,k)=>[I[i-1].get(s^b),k%2?6:1])):new Map()));
 const K=[],B=[];
 D.forEach((U,d)=>{const P=new Map(),Q=[];U.forEach((R,j)=>{let v=new Map([[j,1]]);if(!normal(new Map(R),P,v))Q.push(v);});K.push(Q);B.push(P);});
 return K.map((Z,d)=>{
  const b=B[d+1]||new Map(),betti=Z.length-b.size;
  if(!betti)return [];
  const rr=[betti];
  const N=(z)=>{const r=new Map();for(const [j,v] of z){put(r,T[d][j],v);put(r,j,7-v);}return r;};
  for(let k=1;k<=7;k++){Z=Z.map(N);const M=new Map(b);for(const z of Z)normal(new Map(z),M);rr.push(M.size-b.size);}
  if(rr[7]!==0)throw Error("order");
  const sizes=[];for(let k=1;k<=7;k++){const m=rr[k-1]-2*rr[k]+(rr[k+1]||0);for(let j=0;j<m;j++)sizes.push(k);}
  if(sizes.reduce((a,b)=>a+b,0)!==betti)throw Error("size");
  return sizes;
 });
}
const out=specs.map(([q,...s])=>[q,data(build(...s))]);
if(JSON.stringify(out)!=="[[9777541,[[1],[],[1,7],[1,1],[1],[],[],[]]],[11532043,[[1],[],[],[7,7,7,7],[],[],[]]],[11559307,[[1],[],[],[],[],[],[]]],[9960169,[[1],[],[],[1],[1],[],[],[]]]]")throw Error("Jordan blocks");
```
</details>

<details><summary>Projection and transfer replay</summary>

```js

const specs=[
 [9777541,[1,2,3],[1,2,3],[0],0,false],
 [11532043,[1,2,4],[6,5,3],[0,1],1,false],
 [11559307,[1,2,3],[1,2,4],[0,1],1,false],
 [9960169,[1,2,3],[1,2,4],[0],1,true]];
function build(a,b,s,v,t){const A=Array(t?16:15).fill(0);const edge=(x,y)=>A[x]|=1<<y;
for(let i=0;i<7;i++)for(let j=0;j<7;j++){const d=(j-i+7)%7;if(a.includes(d))edge(i,j);if(b.includes(d))edge(i+7,j+7);if(s.includes(d))edge(i,j+7);else edge(j+7,i);}
for(let i=0;i<7;i++){if(v){edge(i+7,14);edge(14,i);}else{edge(i,14);edge(14,i+7);}}
if(t){edge(14,15);for(let i=0;i<14;i++)edge(15,i);}return A;}


const p=7;
const rho=m=>(m&~16383)|((m&63)<<1)|((m>>6)&1)|((m&8064)<<1)|((m>>6)&128);
const inv=[0,1,4,5,2,3,6];
const put=(R,j,z)=>{const v=((R.get(j)||0)+z)%7;if(v)R.set(j,v);else R.delete(j);};
const add=(R,V,a)=>{for(const [j,z] of V)put(R,j,a*z);};
const lead=R=>{let j=Infinity;for(const k of R.keys())j=Math.min(j,k);return j;};
function normal(R,B,V){while(R.size){
 const j=lead(R),v=R.get(j),x=B.get(j);
 if(x){add(R,x[0],7-v); if(V)add(V,x[1],7-v);}
 else {const f=inv[v];for(const [t,z] of R)R.set(t,z*f%7);if(V)for(const [t,z] of V)V.set(t,z*f%7);B.set(j,[R,V]);return true;}
}return false;}

function chain(A,quot){
 const n=A.length,L=[];
 const can=m=>{let b=m,x=rho(m);while(x!==m){b=Math.min(x,b);x=rho(x);}return b;};
 for(let m=1;m<(1<<n);m++)if(!quot||can(m)===m){let f=m,o=[];while(f){let a=0;for(let x=f;x;x&=x-1){const s=x&-x,j=31-Math.clz32(s);if((A[j]&(f^s))===(f^s)){a=s;break;}}if(!a)break;o.push(a);f^=a;}
  if(!f)(L[o.length-1]??=[]).push([m,o]);
 }
 const I=L.map(V=>new Map(V.map(([s],j)=>[s,j])));
 const D=L.map((V,i)=>V.map(([s,o])=>{const r=new Map;if(i)o.forEach((b,k)=>put(r,I[i-1].get(quot?can(s^b):(s^b)),k%2?6:1));return r;}));
 const K=[],B=[];
 D.forEach((U,d)=>{const P=new Map(),Q=[];U.forEach((R,j)=>{let v=new Map([[j,1]]);if(!normal(new Map(R),P,v))Q.push(v);});K.push(Q);B.push(P);});
 return {L,I,K,B,can};
}
function data(A){const X=chain(A,false),Q=chain(A,true);
 return X.L.map((_,d)=>{
  const B=X.B[d+1]||new Map(),C=Q.B[d+1]||new Map();
  if(!d||!Q.K[d]||Q.K[d].length===C.size)return [];
  const CI=new Map(C),BI=new Map(B);
  for(const z of X.K[d]){
   const w=new Map;for(const [j,v] of z)put(w,Q.I[d].get(Q.can(X.L[d][j][0])),v);
   normal(w,CI);
  }
  for(const z of Q.K[d]){
   const w=new Map;for(const [j,v] of z){
    const m=Q.L[d][j][0];let t=m;for(let k=0;k<7;k++){put(w,X.I[d].get(t),v);t=rho(t);}
   }
   normal(w,BI);
  }
  return [CI.size-C.size,BI.size-B.size];
 });
}
const out=specs.map(([q,...s])=>[q,data(build(...s))]);

if(JSON.stringify(out)!=="[[9777541,[[],[],[2,1],[1,1],[0,1],[],[],[]]],[11532043,[[],[],[],[4,4],[],[],[]]],[11559307,[[],[],[],[],[],[],[]]],[9960169,[[],[],[],[1,0],[0,1],[],[],[]]]]")throw Error("maps");
```
</details>

<details><summary>Integral freeness upstairs</summary>

```js

const specs=[
 [9777541,[1,2,3],[1,2,3],[0],0,false],
 [11532043,[1,2,4],[6,5,3],[0,1],1,false],
 [11559307,[1,2,3],[1,2,4],[0,1],1,false],
 [9960169,[1,2,3],[1,2,4],[0],1,true]];
function build(a,b,s,v,t){const A=Array(t?16:15).fill(0);const edge=(x,y)=>A[x]|=1<<y;
for(let i=0;i<7;i++)for(let j=0;j<7;j++){const d=(j-i+7)%7;if(a.includes(d))edge(i,j);if(b.includes(d))edge(i+7,j+7);if(s.includes(d))edge(i,j+7);else edge(j+7,i);}
for(let i=0;i<7;i++){if(v){edge(i+7,14);edge(14,i);}else{edge(i,14);edge(14,i+7);}}
if(t){edge(14,15);for(let i=0;i<14;i++)edge(15,i);}return A;}



const rho=m=>(m&~16383)|((m&63)<<1)|((m>>6)&1)|((m&8064)<<1)|((m>>6)&128);
function check(A,quot){
 const L=[], n=A.length;
 const can=m=>{let b=m,x=rho(m);while(x!==m){b=Math.min(x,b);x=rho(x);}return b;};
 for(let m=1;m<(1<<n);m++)if(!quot||can(m)===m){let f=m,o=[];while(f){let a=0;for(let x=f;x;x&=x-1){const s=x&-x,j=31-Math.clz32(s);if((A[j]&(f^s))===(f^s)){a=s;break;}}if(!a)break;o.push(a);f^=a;}
  if(!f)(L[o.length-1]??=[]).push([m,o]);}
 const I=L.map(V=>new Map(V.map(([s],j)=>[s,j]))),D=[0];
 for(let d=1;d<L.length;d++){
  const B=new Map();
  for(const [s,o] of L[d]){
   const r=new Map();const put=(j,x)=>{const z=(r.get(j)||0n)+x;if(z)r.set(j,z);else r.delete(j);};
   o.forEach((b,k)=>put(I[d-1].get(quot?can(s^b):(s^b)),k%2?-1n:1n));
   while(r.size){let j=Infinity;for(const k of r.keys())j=Math.min(j,k);
    const v=r.get(j),u=B.get(j);
    if(u)for(const [i,x] of u)put(i,-v*x);
    else{
     if(v!==1n&&v!==-1n)return {bad:[d,j,v.toString()]};
     if(v===-1n)for(const [i,x] of r)r.set(i,-x);
     B.set(j,r);break;
    }
   }
  }
  D.push(B.size);
 }
 return L.map((l,i)=>l.length-D[i]-(D[i+1]||0));
}
const out=specs.map(([q,...s])=>[q,check(build(...s),false)]);
if(JSON.stringify(out)!=="[[9777541,[1,0,8,2,1,0,0,0]],[11532043,[1,0,0,28,0,0,0]],[11559307,[1,0,0,0,0,0,0]],[9960169,[1,0,0,1,1,0,0,0]]]")throw Error("integral flag pivots");
```
</details>

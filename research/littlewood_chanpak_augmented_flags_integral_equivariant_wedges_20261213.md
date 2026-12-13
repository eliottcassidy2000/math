# The augmented sevenfold flags are integral wedges; one is an equivariant wedge

This upgrades [Lagrange's signed cell-orbit ranks](https://github.com/eliottcassidy2000/math/commit/089c30d07c0c2574875747bd708866bcdb049b8c) and uses exactly the same four representatives, not every tournament realizing a given height. Put X for the simplicial complex of transitive subtournaments of the upper witness, and Y for its actual cell-orbit quotient by the cyclic rotation G=C7. Write kS^d for a wedge of k spheres.

| p | X | Y | Stronger assertion |
|---:|---|---|---|
| 9,777,541 | 8S² ∨ 2S³ ∨ S⁴ | 2S² ∨ 2S³ ∨ S⁴ | All integral degree-two cup products vanish on both sides |
| 11,532,043 | 28S³ | 4S³ | X is equivariantly four free G-orbits of S³ joined at the fixed point |
| 11,559,307 | point | point | X is G-contractible |
| 9,960,169 | S³ ∨ S⁴ | S³ ∨ S⁴ | Consistent with the [known degrees (1,7) of the quotient map](https://github.com/eliottcassidy2000/math/commit/bcd624835f463140473fa73958be80f01bed554a); no new map degrees claimed |

## 1. Integer certificate and the potentially nontrivial four-cell

Orient every cell by its directed vertex order, which is compatible with every face and with rotation. For quotient cells, send every actual face to its canonical orbit and add all signed occurrences, even if a face orbit appears more than once. After collapsing a spanning tree of the one-skeleton in the usual fundamental-group presentation, repeatedly use triangular relators with exactly one unkilled edge occurrence. No generators survive on any of the eight complexes. This is a pi_1 certificate, not an inference from H_1.

Every nonzero block of each boundary matrix reduces by pivots of absolute value one. These split off unit diagonal blocks by integral column and row operations, so each image is primitive and the homology is torsion-free. The quoted ranks reproduce over Z. The largest absolute intermediate elimination coefficient is 15. Standard Hurewicz and Whitehead give the contractible and single-degree rows directly. For the S³ ∨ S⁴ row one picks an H3 generator by Hurewicz and then lifts an H4 generator by relative Hurewicz.

The 9,777,541 row has a possible genuine attaching map S³→(wedge of 2-spheres and 3-spheres). The replay builds an integral generating basis of degree-two cocycles by unit elimination with tracked column operations. It finds a degree-four cycle nonzero modulo boundaries (a primitive generator is not needed here, since H4 is infinite cyclic) and evaluates every integral pairwise Alexander–Whitney cup on it. The upper calculation uses 99 cocycle generators and a cycle supported on 110 cells; the quotient uses 15 and 16 respectively. Every entry in both tests is exactly zero.

To conclude, first map a wedge of 2-spheres to either simply connected complex using Hurewicz and a basis of H2. Relative Hurewicz then lifts a basis of H3 to maps of 3-spheres because the boundary into pi2 of the wedge injects into the target. The enlarged wedge maps isomorphically on homology through dimension 3. Its mapping-cylinder pair is 3-connected and relative Hurewicz realizes the H4 generator by one relative 4-cell. The attaching map has zero projections to the 3-spheres since its homological boundary is zero. By [Hilton's wedge calculation](https://doi.org/10.1112/jlms/s1-30.2.154) its remaining coordinates are the Hopf generators on individual 2-spheres and the pairwise Whitehead products. These coordinates, up to orientation, are respectively the diagonal and off-diagonal entries of the integral cup pairing on the resulting four-cell complex: the basic tests are the Hopf attachment and the top cell of S²×S². Since all those entries vanish, the attaching map is null. The resulting wedge map is a homology equivalence of simply connected CW complexes, hence a homotopy equivalence.

## 2. Integral and equivariant, not just a regular character

For X at p=11,532,043 its fixed subcomplex F is a point. Indeed a nonidentity rotation stabilizing a transitive face must fix its vertices one by one because the transitive order is rigid. Since G has prime order, every other orbit of cells is free. The relative cellular chain complex C(X,F) is bounded and free over R=Z[C7], with unique homology H3, which is free of rank 28 over Z.

In this situation H3 is a stably free R-module. Split the exact portion of the complex below degree 3 starting from the bottom, using projectivity. Split the exact portion above degree 3 starting at the top: the injections there are Z-split (the cokernels are free lattices, including the final cokernel H3). A free R-lattice and every direct summand of it is relatively injective for Z-split maps. For a copy of R this follows by identifying R with functions G→Z: extend the identity-coordinate Z-functional using the Z-splitting and recover the equivariant extension by translation. Iterate until only H3 remains, together with the split acyclic pairs. The alternating sum in K0 now gives [H3]=4[R], hence stable freeness. The commutative Noetherian ring R is integral and finite over Z in the sense of an integral extension, so has Krull dimension one (it is not asserted to be a domain). [Bass cancellation](https://www.numdam.org/item/PMIHES_1964__22__5_0.pdf) makes this rank-four stably free module genuinely free.

Choose four R-basis generators of H3, represent them by four based 3-spheres by Hurewicz, and extend equivariantly over their translates. The map from the wedge of four free G-orbits of spheres is an ordinary homotopy equivalence and an equivalence on fixed spaces. Those are the only subgroup tests for this prime-order group, so the [equivariant Whitehead theorem](https://doi.org/10.1016/j.topol.2022.108179) makes it a G-homotopy equivalence. In this model the quotient map really folds each orbit of seven spheres onto one sphere. At p=11,559,307, instead both the ordinary and fixed spaces are contractible; the inclusion of the fixed point is a G-homotopy equivalence by the same theorem.

## Replay (Node.js)

```js
const certified=(()=>{
const specs=[
 [9777541,[1,2,3],[1,2,3],[0],0,false],
 [11532043,[1,2,4],[6,5,3],[0,1],1,false],
 [11559307,[1,2,3],[1,2,4],[0,1],1,false],
 [9960169,[1,2,3],[1,2,4],[0],1,true]];
function build(a,b,s,v,t){const A=Array(t?16:15).fill(0);const edge=(x,y)=>A[x]|=1<<y;
for(let i=0;i<7;i++)for(let j=0;j<7;j++){const d=(j-i+7)%7;if(a.includes(d))edge(i,j);if(b.includes(d))edge(i+7,j+7);if(s.includes(d))edge(i,j+7);else edge(j+7,i);}
for(let i=0;i<7;i++){if(v){edge(i+7,14);edge(14,i);}else{edge(i,14);edge(14,i+7);}}
if(t){edge(14,15);for(let i=0;i<14;i++)edge(15,i);}return A;}

function statsP(A,p,quo){
 const n=A.length;
 const rho=m=>(m&~16383)|((m&63)<<1)|((m>>6)&1)|((m&8064)<<1)|((m>>6)&128);
 const can=m=>{let b=m,x=rho(m);while(x!==m){b=Math.min(x,b);x=rho(x);}return b;};
 const ord=(m)=>{const arr=[];while(m){let found=false;for(let x=m;x;x&=x-1){const s=x&-x,j=31-Math.clz32(s);if((A[j]&(m^s))===(m^s)){arr.push(s);m^=s;found=true;break;}}if(!found)return null;}return arr;};
 const L=[];
 for(let m=1;m<(1<<n);m++)if(!quo||can(m)===m){const o=ord(m);if(o)(L[o.length-1]??=[]).push([m,o]);}
 const rk=(rows,idx)=>{const piv=new Map();
  for(const [s,o] of rows){
   const r=new Map();
   o.forEach((bit,j)=>{const k=idx.get(quo?can(s^bit):s^bit),v=((r.get(k)||0)+(j%2?p-1:1))%p;if(v)r.set(k,v);else r.delete(k);});
   while(r.size){
    let k=Infinity;for(const t of r.keys())k=Math.min(k,t);
    if(!piv.has(k)){let inv=1;while(inv*r.get(k)%p!==1)inv++;for(const [i,x] of r)r.set(i,x*inv%p);piv.set(k,r);break;}
    const v=r.get(k);for(const [i,x] of piv.get(k)){const y=((r.get(i)||0)+(p-v)*x)%p;if(y)r.set(i,y);else r.delete(i);}
   }
  }
  return piv.size;
 };
 const D=L.map((V,i)=>!i?0:rk(V,new Map(L[i-1].map(([s],j)=>[s,j]))));
 return L.map((l,i)=>l.length-D[i]-(D[i+1]||0));
}

function topCert(A,quo){
 const n=A.length,rho=m=>(m&~16383)|((m&63)<<1)|((m>>6)&1)|((m&8064)<<1)|((m>>6)&128);
 const can=m=>{if(!quo)return m;let b=m,x=rho(m);while(x!==m){b=Math.min(x,b);x=rho(x);}return b;};
 function ord(m){const a=[];while(m){let found=false;for(let x=m;x;x&=x-1){let s=x&-x,i=31-Math.clz32(s);if((A[i]&(m^s))===(m^s)){a.push(s);m^=s;found=true;break;}}if(!found)return null;}return a;}
 const L=[];
 for(let m=1;m<1<<n;m++)if(can(m)===m){let o=ord(m);if(o)(L[o.length-1]??=[]).push([m,o]);}
 const seen=new Set([L[0][0][0]]), tree=new Set();
 while(seen.size<L[0].length){let moved=false;for(let [s,[u,v]] of L[1])if(seen.has(can(u))!==seen.has(can(v))){seen.add(can(u));seen.add(can(v));tree.add(s);moved=true;}if(!moved)throw Error("disconnected");}
 let N;do{N=tree.size;for(let [s,[a,b,c]] of L[2]){const out=[can(a|b),can(b|c),can(a|c)].filter(v=>!tree.has(v));if(out.length===1)tree.add(out[0]);}}while(N!==tree.size);
 function rankZ(k){
  const idx=new Map(L[k-1].map(([s],j)=>[s,j]));const rows=L[k].map(([s,o])=>{const q=new Map();o.forEach((b,j)=>{let c=idx.get(can(s^b));let t=(q.get(c)??0)+(j%2?-1:1);if(t)q.set(c,t);else q.delete(c);});return q;});
  let piv=0, size=0;while(rows.some(r=>r.size)){
   const i=rows.findIndex(r=>[...r.values()].some(v=>Math.abs(v)===1));
   if(i<0)throw Error("non-unit residual");
   const u=rows[i], [j,v]=[...u].find(([_,x])=>Math.abs(x)===1);rows.splice(i,1);piv++;
   for(const r of rows){const coeff=r.get(j)??0;if(!coeff)continue;for(const [k,w] of u){const val=(r.get(k)??0)-coeff*v*w;size=Math.max(size,Math.abs(val));if(!Number.isSafeInteger(val))throw Error("unsafe");if(val)r.set(k,val);else r.delete(k);}}
  }return [piv,size];
 }
 const ranks=L.map((_,k)=>k?rankZ(k):[0,0]);
 return {cells:L.map(l=>l.length),betti:L.map((l,i)=>l.length-ranks[i][0]-(ranks[i+1]?.[0]??0)), obstruction:L[1].length-tree.size,ranks};
}
return specs.map(([p,...s])=>[p,topCert(build(...s),false),topCert(build(...s),true)]);
})();
const products=(()=>{
const specs=[
 [9777541,[1,2,3],[1,2,3],[0],0,false],
 [11532043,[1,2,4],[6,5,3],[0,1],1,false],
 [11559307,[1,2,3],[1,2,4],[0,1],1,false],
 [9960169,[1,2,3],[1,2,4],[0],1,true]];
function build(a,b,s,v,t){const A=Array(t?16:15).fill(0);const edge=(x,y)=>A[x]|=1<<y;
for(let i=0;i<7;i++)for(let j=0;j<7;j++){const d=(j-i+7)%7;if(a.includes(d))edge(i,j);if(b.includes(d))edge(i+7,j+7);if(s.includes(d))edge(i,j+7);else edge(j+7,i);}
for(let i=0;i<7;i++){if(v){edge(i+7,14);edge(14,i);}else{edge(i,14);edge(14,i+7);}}
if(t){edge(14,15);for(let i=0;i<14;i++)edge(15,i);}return A;}

function statsP(A,p,quo){
 const n=A.length;
 const rho=m=>(m&~16383)|((m&63)<<1)|((m>>6)&1)|((m&8064)<<1)|((m>>6)&128);
 const can=m=>{let b=m,x=rho(m);while(x!==m){b=Math.min(x,b);x=rho(x);}return b;};
 const ord=(m)=>{const arr=[];while(m){let found=false;for(let x=m;x;x&=x-1){const s=x&-x,j=31-Math.clz32(s);if((A[j]&(m^s))===(m^s)){arr.push(s);m^=s;found=true;break;}}if(!found)return null;}return arr;};
 const L=[];
 for(let m=1;m<(1<<n);m++)if(!quo||can(m)===m){const o=ord(m);if(o)(L[o.length-1]??=[]).push([m,o]);}
 const rk=(rows,idx)=>{const piv=new Map();
  for(const [s,o] of rows){
   const r=new Map();
   o.forEach((bit,j)=>{const k=idx.get(quo?can(s^bit):s^bit),v=((r.get(k)||0)+(j%2?p-1:1))%p;if(v)r.set(k,v);else r.delete(k);});
   while(r.size){
    let k=Infinity;for(const t of r.keys())k=Math.min(k,t);
    if(!piv.has(k)){let inv=1;while(inv*r.get(k)%p!==1)inv++;for(const [i,x] of r)r.set(i,x*inv%p);piv.set(k,r);break;}
    const v=r.get(k);for(const [i,x] of piv.get(k)){const y=((r.get(i)||0)+(p-v)*x)%p;if(y)r.set(i,y);else r.delete(i);}
   }
  }
  return piv.size;
 };
 const D=L.map((V,i)=>!i?0:rk(V,new Map(L[i-1].map(([s],j)=>[s,j]))));
 return L.map((l,i)=>l.length-D[i]-(D[i+1]||0));
}

function cup(A,quo){
const n=A.length,rho=m=>(m&~16383)|((m&63)<<1)|((m>>6)&1)|((m&8064)<<1)|((m>>6)&128);
const can=m=>{if(!quo)return m;let b=m,x=rho(m);while(x!==m){b=Math.min(x,b);x=rho(x);}return b;};
const L=[];
for(let m=1;m<1<<n;m++)if(can(m)===m){let R=m,o=[];while(R){let b;for(let t=R;t;t&=t-1){const u=t&-t;if((A[31-Math.clz32(u)]&(R^u))===(R^u)){b=u;break;}}if(!b)break;R^=b;o.push(b);}if(!R)(L[o.length-1]??=[]).push([m,o]);}

const I=L.map(Q=>new Map(Q.map(([s],i)=>[s,i])));
function add(o,p,m){for(const [i,x] of p){const z=(o.get(i)??0)+m*x;if(!Number.isSafeInteger(z))throw Error("overflow");if(z)o.set(i,z);else o.delete(i);}}
const D=L.map((Q,k)=>k?Q.map(([m,o])=>{let R=new Map();o.forEach((b,j)=>add(R,new Map([[I[k-1].get(can(m^b)),j%2?-1:1]]),1));return R;}):[]);
function unitSplit(cols,track=false){const Q=cols.map(q=>new Map(q)), T=Q.map((_,i)=>new Map([[i,1]])), P=[];
 while(Q.some(x=>x.size)){
  let i=Q.findIndex(x=>[...x.values()].some(t=>Math.abs(t)===1));if(i<0)throw Error("no unit");
  let W=Q[i],U=T[i],[j,k]=[...W].find(([_,t])=>Math.abs(t)===1);Q.splice(i,1);T.splice(i,1);P.push([j,k,W]);
  Q.forEach((v,l)=>{let m=v.get(j)??0;if(m){add(v,W,-m*k);if(track)add(T[l],U,-m*k);}});
 }
 return {P,T};
}
const slots=L[2].map(()=>new Map());D[3].forEach((v,j)=>{for(const [i,x] of v)slots[i].set(j,x);});
const co=unitSplit(slots,true).T;
const ker=unitSplit(D[4],true).T, P=unitSplit(D[5]).P;
function red(v){const x=new Map(v);for(const [j,k,w] of P){const m=x.get(j)??0;if(m)add(x,w,-m*k);}return x;}
const z=ker.find(v=>red(v).size);if(!z)throw Error("no H4 cycle");
const mat=co.map(a=>co.map(b=>{let s=0;for(const [j,k] of z){const [,o]=L[4][j],u=can(o[0]|o[1]|o[2]),v=can(o[2]|o[3]|o[4]);s+=k*(a.get(I[2].get(u))??0)*(b.get(I[2].get(v))??0);}if(!Number.isSafeInteger(s))throw Error("overflow");return s;}));
return {c:co.length,z:z.size,max:Math.max(...mat.flat().map(Math.abs))};

}
const A=build(...specs[0].slice(1));return [cup(A,false),cup(A,true)];
})();
const signature=certified.map(([p,x,y])=>[p,x.betti.slice(2,5),y.betti.slice(2,5),x.obstruction,y.obstruction]);
if(JSON.stringify(signature)!=="[[9777541,[8,2,1],[2,2,1],0,0],[11532043,[0,28,0],[0,4,0],0,0],[11559307,[0,0,0],[0,0,0],0,0],[9960169,[0,1,1],[0,1,1],0,0]]")throw Error("integral boundary / pi1 certificate");
if(JSON.stringify(products)!=='[{"c":99,"z":110,"max":0},{"c":15,"z":16,"max":0}]')throw Error("cup form");
console.log(JSON.stringify({signature,products}));
```

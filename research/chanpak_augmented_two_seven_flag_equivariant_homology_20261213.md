# A fixed spectator changes what the sevenfold flag quotient remembers

The [bare two-rotation cores](https://github.com/eliottcassidy2000/math/commit/9b5442a910a6845a85569ccfa3287456c120bdd0) have free sevenfold actions on their transitive flags. The [four augmented witness boards](https://github.com/eliottcassidy2000/math/commit/22963670aca622c431ee6384925b962d947c7cbc) are different: their fixed face is a vertex or an edge. Both the original flag and its actual cell-orbit quotient were counted with signed boundaries.

## Homology of the chosen boards and their quotients

For each row the triples are ranks in degrees 2, 3 and 4; in degree zero every space has rank one, and all other degrees vanish in the reported fields. The same table is exact over each of F₂, F₃, F₇ and F₁₁. We use the explicit representatives in the cited witness table, not every possible 15- or 16-vertex isomorphism class with a given count.

| Prime cofactor | Order | Flag | Sevenfold quotient |
|---:|---:|---:|---:|
| 9,777,541 | 15 | (8, 2, 1) | (2, 2, 1) |
| 11,532,043 | 15 | (0, 28, 0) | (0, 4, 0) |
| 11,559,307 | 15 | (0, 0, 0) | (0, 0, 0) |
| 9,960,169 | 16 | (0, 1, 1) | (0, 1, 1) |

The two equal-rank cases in the table are not a claim that the corresponding quotient map is a homotopy equivalence. Nor does agreement among these field computations certify integral torsion-freeness.

The quotient is computed as a CW complex with one open cell for each orbit of transitive faces, not as the flag of a quotient tournament. A face stabilized by a nonidentity rotation is fixed pointwise: its transitive order is rigid. Its vertices are therefore spectators. Orient every face by its directed order. The rotation preserves that ordered orientation even when the representatives are reindexed. In the orbit-chain boundary project every actual face with its sign and sum multiplicities. This works in characteristic seven as well as away from seven; the latter case has the extra simplification that coinvariants are exact by averaging.

## Which cycles turn with the seven-rotation?

Over F₂ write R for the seven-dimensional regular module of C₇. The fixed subcomplex of each of these chosen boards is the contractible simplex of spectators. Every relative chain group after removing it is a sum of copies of R, so the reduced equivariant Euler characteristic is a virtual multiple of R. This yields the full graded module from the table in these cases:

- **9,777,541:** H₂ = R ⊕ F₂. The two classes of H₃ and the one of H₄ are trivial representations. Indeed nontrivial simple F₂[C₇]-modules have dimension three (the nontrivial seventh roots split into two Frobenius orbits of size three). In the Euler sum only H₂ can contain them, so they occur once each.
- **11,532,043:** H₃ = 4R, with no other reduced homology. The quotient cuts the 28-dimensional group to four dimensions.
- **11,559,307:** no reduced homology for either complex in the checked fields.
- **9,960,169:** one trivial line each in H₃ and H₄. The sevenfold quotient therefore erases neither of the two classes that cancel in Euler characteristic.

One more distinction from the bare flags: for the first augmented board the [upstairs flag is simply connected](https://github.com/eliottcassidy2000/abstract-structures/blob/374b55e9863d9c9ef90a846c544c2201402bfef8/matrix-tournament/first-nonmodular-seven-rotation-prime-cofactor.md). Its quotient is also simply connected. Represent a loop by an edge loop based at the fixed spectator. A lift of each edge can be translated to start at the current lifted vertex; the fiber of the basepoint is a singleton, so the lift closes. Contract it upstairs and project the contraction. This does not work for the bare seven-sheet covers, which have no fixed basepoint. It applies likewise to the [simply connected 16-vertex flag](https://github.com/eliottcassidy2000/math/commit/8f3556093c458715c6103fc29366b2637a9ee71c), using either of its fixed spectators.

### Replay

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
const out=specs.map(([q,...s])=>[q,...[2,3,7,11].map(p=>[p,statsP(build(...s),p,false),statsP(build(...s),p,true)])]);

const want=["8,2,1:2,2,1","0,28,0:0,4,0","0,0,0:0,0,0","0,1,1:0,1,1"];
out.forEach(([q,...F],i)=>F.forEach(([p,U,V])=>{
 if(U[0]!==1||V[0]!==1||U[1]||V[1]||U.slice(5).some(Boolean)||V.slice(5).some(Boolean)||
   U.slice(2,5)+":"+V.slice(2,5)!==want[i])throw Error([q,p,U,V]);
}));
```

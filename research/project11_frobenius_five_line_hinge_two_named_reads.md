# The actual mod-25 obstruction is a five-line hinge

Work on the [actual mixed fourth-defect chart](https://github.com/eliottcassidy2000/math/blob/6d91da63c74008f0dd3d5ebc12a878b939b1e59f/research/project11_actual_mixed_quotient_frobenius_cycle_obstruction.md), not the quadratic approximation. Fix nonzero residue separation t=e−d mod 5, take d=0 at the reference phase, and write the quotient in that residue class as u+5x with x∈F5⁵. Transport each phase's two affine membership equations back by the lifted Frobenius. Their combined coefficient rank is three. Quotient the digit space by their common two-dimensional kernel K_t; each phase is now a line in F5³.

**All five lines are coplanar and pairwise meet. They have exactly two distinct triple points and four double points.** The two triples share a unique phase line, the hinge. For t=1,2,3,4 its phase is 3,0,2,4 respectively (phases numbered 0–4). The two other lines at one endpoint are disjoint as labels from the two at the other endpoint. Thus pairwise compatibility alone is completely uninformative here: every pair passes, but gluing needs the two triple lifts on the hinge to agree. Each quotient point lifts to 25 original digits. The coplanarity also follows from the incidence geometry once pairwise intersection, distinct directions and the two distinct triple points are checked: choose two lines through one triple; the two from the other triple meet each in different points, forcing them to lie in the same plane.

**One scalar if the separation is named; two fixed covectors for all four separations.** Compare scalar values on the two triple lifts. To be independent of choosing either lift representative, the covector must annihilate K_t. Its difference is then unchanged by a common translation of the frame. A suitable covector sees a nonzero difference, whereas a mere common reframe cannot turn equality into inequality. In the pinned digit coordinates, (2,4,4,1,0) works for t=1,2 and (4,1,2,1,1) for t=3,4. No single covector works for all four (the intersection of the four annihilators has no nonzero element, or check the finite menu in the replay). The word “scalar” means a relative scalar difference, not recovery of either five-coordinate representative. This prices just the hinge test.

**Exact augmentation cost at this precision.** A full Frobenius orbit can be obtained retaining all existing words by adding two words, and no fewer: its intersection count with the original chart is at most three, attained at a triple point. Adding the two missing phases for all lifts over one triple point costs exactly 50 words and completes 25 orbits for that separation; selecting one triple point in each of the four separations costs 200 added words and completes 100 orbits. All orbits are disjoint and each visits d=0 only once. This is a minimal augmentation of the finite membership sets for those orbit counts, not a Frobenius-stable global object or an integral comparison construction.

## Replay
Append to the [pinned actual-defect fixture](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3fbfce773c3233f48a6f62531d9164a7d375e071/replay/degree60-actual-fourth-residual-second-digit.cjs). This extracts the affine lines directly from the mod-25 quotient words.
```js

let S=V(1,1),x=V(1);for(let i=0;i<5;i++)x=mul(x,S);S=add(S,add(x,scale(add(S,V(1),25),-1,25),25),25);
function inv(e){let i=V(1),v=e;for(let n=3123;n;n>>=1,v=mul(v,v,5))if(n&1)i=mul(i,v,5);i=mul(i,add(V(2),scale(mul(e,i),-1)));if(!eq(mul(e,i),V(1)))throw Error("inverse");return i;}
const U=[...new Map(entries.map(a=>[a.e.join(),{d:a.b%5,v:a.e,i:inv(a.e)}])).values()];
const B=new Map();for(const a of U)for(const b of U)if(a.d!==b.d){let z=mul(a.v,b.i); B.set(z.join(),[a.d,b.d]);}
const ds=[0,1,2,3,4],D=Array.from({length:3125},(_,n)=>ds.map(i=>Math.floor(n/5**i)%5)),dot=(a,b)=>mod(a.reduce((s,x,i)=>s+x*b[i],0),5);
function rank(A){A=A.map(x=>x.slice());let r=0;for(let c=0;c<A[0].length&&r<A.length;c++){let j=A.findIndex((v,i)=>i>=r&&v[c]);if(j<0)continue;[A[r],A[j]]=[A[j],A[r]];let b=ds.find(x=>mod(x*A[r][c],5)===1);A[r]=A[r].map(x=>mod(x*b,5)); for(let k=r+1;k<A.length;k++){let v=A[k][c];A[k]=A[k].map((x,i)=>mod(x-v*A[r][i],5));}r++;}return r;}
const phaseBanks=Array.from({length:5},()=>Array.from({length:5},()=>[]));
for(const [k,[d,e]] of B)phaseBanks[d][e].push(k.split(",").map(Number));

const ans=[];
const lin=x=>x.slice(0,5), scalar=(a,s)=>a.map(x=>mod(s*x,5));
for(let t=1;t<5;t++){
 const banksEq=[], u=phaseBanks[0][t][0].map(x=>x%5);
 let z=u,b=ds.map(i=>V(...ds.map(j=>+(i===j))));
 for(let k=0;k<5;k++){const L=phaseBanks[k][(t+k)%5],c=L[0],W=L.map(v=>v.map((x,i)=>mod((x-c[i])/5,5)));
 const normals=D.filter(y=>W.every(v=>dot(v,y)===0));
 const p=normals.find(y=>y.some(Boolean)),q=normals.find(y=>!ds.some(s=>eq(y,scale(p,s,5))));
 const offset=c.map((x,i)=>mod((x-z[i])/5,5));
 banksEq.push([p,q].map(n=>[...b.map(v=>dot(n,v)),dot(n,offset)]));
 z=ev(z,S,25);b=b.map(v=>ev(v,S,5));}
 const basis=[];for(const a of banksEq.flat().map(lin))if(a.some(Boolean)&&(!basis.length||rank(basis.concat([a]))>basis.length))basis.push(a);
 const project=x=>basis.map(v=>dot(v,x));
 const K=D.filter(x=>project(x).every(y=>y===0));
 const sets=banksEq.map(R=>[...new Set(D.filter(x=>R.every(a=>dot(lin(a),x)===a[5])).map(x=>project(x).join()))]);
 const dir=sets.map(L=>{const X=L.map(x=>x.split(",").map(Number)),d=X[1].map((v,i)=>mod(v-X[0][i],5));return scalar(d,ds.find(s=>mod(s*d.find(Boolean),5)===1));});
 const vertices=sets.map((R,i)=>R.filter(x=>sets[(i+1)%5].includes(x)));
 const delta=vertices.map(([v],i)=>v.split(",").map((x,j)=>mod(Number(x)-Number(vertices[(i+4)%5][0].split(",")[j]),5)));
 const lens=sets.map((R,i)=>sets.map(C=>R.filter(x=>C.includes(x)).length));
 const shortcuts=[...new Set(sets.flat())].map(x=>[x,sets.map((s,i)=>s.includes(x)?i:-1).filter(i=>i>=0)]).filter(([,a])=>a.length>=2);
 const B=basis.map(x=>x.join());
 ans.push({t,basis:B,K:K.slice(0,6),sets,dir,vertices,delta,lens,shortcuts});
}
console.log(ans);
const masks=f=>ans.reduce((mask,a)=>{
 const [P,Q]=a.shortcuts.filter(([,s])=>s.length===3);
 const d=Q[0].split(",").map((x,i)=>mod(Number(x)-Number(P[0].split(",")[i]),5));
 const N=a.basis.map(s=>s.split(",").map(Number));
 return mask | (D.some(u=>!u[3]&&!u[4]&&eq(f,f.map((_,i)=>mod(u[0]*N[0][i]+u[1]*N[1][i]+u[2]*N[2][i],5)))&&dot(u.slice(0,3),d)) ? 1<<(a.t-1):0);
},0);
for(const a of ans){
 const hist=a.shortcuts.reduce((o,[,I])=>(o[I.length]=(o[I.length]??0)+1,o),{});
 const V=a.shortcuts.filter(([,I])=>I.length===3);
 if(a.lens.some((R,i)=>R.some((x,j)=>x!==(i===j?5:1)))||hist[3]!==2||hist[2]!==4||V[0][1].filter(i=>V[1][1].includes(i)).length!==1)throw Error("hinges");
}
if(masks([2,4,4,1,0])!==3||masks([4,1,2,1,1])!==12||D.some(f=>masks(f)===15))throw Error("covectors");

```

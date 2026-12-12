# The twelve repair relations are precisely the outer-fused group orbits

The [repair walk scheme](https://github.com/eliottcassidy2000/math/commit/82d0fc387e64688876c42b38a86c4929542398bb) is Schurian: its twelve colors are exactly point-stabilizer orbits, not just closed numerical classes. More precisely, fixing the three chart names yields **33** orbits; the chart S₃ fuses them to twelve. The repair states are the 1,750 triangles of the three-chart graph and form a transitive orbit, as in the [Sylow identification](https://app.slack.com/archives/C0CR5PHT4LR/p1797069891238659). The computation below fixes one triangle and enumerates its stabilizer directly on the 525 chart objects. It does not have to build the abstract unitary group.

## Exact fusion

The first column is the walk signature (Z⁰,Z¹,Z²,Z³,Z⁴) from the fixed repair state, where Z is repair adjacency. The second is the full orbit length; the last gives the number and lengths of the inner orbits in it.

| Signature | Full size | Fixed-chart orbits |
|---|---:|---|
| 1,0,30,42,2802 | 1 | 1 |
| 0,0,0,4,312 | 27 | three of 9 |
| 0,0,0,21,381 | 144 | two of 72 |
| 0,0,3,16,706 | 144 | two of 72 |
| 0,0,0,11,435 | 432 | six of 72 |
| 0,0,0,11,400 | 216 | three of 72 |
| 0,0,0,15,415 | 432 | six of 72 |
| 0,1,1,95,617 | 18 | two of 9 |
| 0,0,1,17,507 | 144 | two of 72 |
| 0,0,1,10,509 | 108 | three of 36 |
| 0,0,2,22,582 | 72 | two of 36 |
| 0,1,2,91,638 | 12 | one of 12 |

In particular the two fourth-walk-only colors (435 and 400) are a six-sheet and a three-sheet fusion of the same inner orbit size of 72. They cannot be one outer orbit. Physical repair adjacency also retains an 18-neighbor relation whose two inner orbits exchange, and a 12-neighbor relation that remains one inner orbit.

## Proof and replay

Start with the variable g for the 525-node chart adjacency from the [triality construction](https://github.com/eliottcassidy2000/math/commit/531e5cfb41a9826072342e5c72e227d468c498e9) (called Y there). Use the calculation below. On the chart graph pin the root triangle and prescribe each of the six possible permutations of the chart letters. Equitable refinement compares both graphs with the same dictionary of colors and kills a branch only when a class has a different size. Individualization tries every image in the compatible target class, and a discrete leaf is accepted only by a literal adjacency-preserving permutation. This is complete for each prescribed action. Each chart permutation yields exactly 72 automorphisms fixing the root triangle. Their maps on all triangles give the full stabilizer orbits, and the identity chart permutation gives the inner ones. Each computed orbit has just one walk signature, and different orbits give different signatures. Because the group is transitive on triangles, the root calculation is sufficient. No larger automorphism group could merge two classes with different invariant walk signatures.


```js
{
const n=g.length;
const tri=[];for(let a=0;a<175;a++)for(const b of g[a])if(b>=175&&b<350){let c=g[a].find(c=>c>=350&&g[b].includes(c));tri.push([a,b,c]);}
const id=(v)=>[...v].sort((a,b)=>a-b).join(','),ix=new Map(tri.map((v,i)=>[id(v),i]));
const roots=tri[0],cl=g.map((_,i)=>Math.floor(i/175));let calls=0;let inner;
const rr=cl.map((x,i)=>roots.includes(i)?x+3:x);
function all(ca,cb,out){
const K=(c,i)=>c[i]+';'+g[i].map(j=>c[j]).sort((a,b)=>a-b).join(',');
function ref(a,b){for(;;){
 const enc=new Map(),cv=c=>c.map((_,i)=>{let k=K(c,i);if(!enc.has(k))enc.set(k,enc.size);return enc.get(k)});
 const c=cv(a),d=cv(b),ac=Array.from({length:enc.size},()=>[]),bc=Array.from({length:enc.size},()=>[]);
 for(let i=0;i<n;i++){ac[c[i]].push(i);bc[d[i]].push(i)}
 if(ac.some((X,i)=>X.length!==bc[i].length))return;
 if(enc.size===new Set(a).size)return {c,d,ac,bc};a=c;b=d;
}}
function walk(a,b){
 calls++;const z=ref(a,b);if(!z)return;
 const {c,d,ac,bc}=z;let k=-1;
 for(let i=0;i<ac.length;i++)if(ac[i].length>1&&(k<0||ac[i].length<ac[k].length))k=i;
 if(k<0){const f=c.map(i=>bc[i][0]);if(g.every((N,i)=>N.every(j=>g[f[i]].includes(f[j]))))out(f);return;}
 const ca=c.slice();ca[ac[k][0]]=ac.length;
 for(const j of bc[k]){const cb=d.slice();cb[j]=ac.length;walk(ca,cb);}
}walk(ca,cb);
}
const orbit=tri.map((_,i)=>new Set([i])),perms=[];
for(let a=0;a<3;a++)for(let b=0;b<3;b++)if(b!==a){let m=[a,b,3-a-b],num=0;
all(rr,rr.map(x=>m[x%3]+(x>=3?3:0)),p=>{num++;perms.push(p);tri.forEach((v,i)=>orbit[i].add(ix.get(id(v.map(x=>p[x])))));});
if(num!==72)throw Error('root stabilizer coset');if(a===0&&b===1)inner=orbit.map(x=>[...x]);}
let seen=new Set(),hs={};for(let i=0;i<orbit.length;i++)if(!seen.has(i)){for(let u of orbit[i])seen.add(u);hs[orbit[i].size]=(hs[orbit[i].size]||0)+1;}
if(Object.values(hs).reduce((x,y)=>x+y,0)!==12)throw Error('orbit count');
const T=tri,orb=orbit.map(x=>[...x]);
const Z=T.map(f=>{
 const v=new Int16Array(525),w=new Int16Array(525),x=new Int16Array(525);
 for(const i of f){v[i]=1;for(const j of g[i])w[j]++;}
 for(let i=0;i<525;i++)if(w[i])for(const j of g[i])x[j]+=w[i];
 const a=v.map((z,i)=>2+10*z+5*w[i]-x[i]);
 if(a.some(x=>x!==0&&x!==2))throw Error('patch');
 return T.flatMap((F,j)=>F.every(i=>a[i]===2)?[j]:[]);
});
if(Z.some((x,i)=>x.length!==30||x.includes(i)||x.some(j=>!Z[j].includes(i))))throw Error('Z');
let v=T.map((_,i)=>+(i===0)), vs=[v];
for(let i=0;i<4;i++){v=Z.map(N=>N.reduce((s,j)=>s+v[j],0));vs.push(v)}
let seen=new Set(),hs=new Set(), table=[];
for(let i=0;i<T.length;i++)if(!seen.has(i)){
 const sig=j=>vs.map(x=>x[j]).join(',');
 const s=sig(i);if(hs.has(s))throw Error('duplicate orbit signature');hs.add(s);
 for(const j of orb[i]){seen.add(j);if(sig(j)!==s)throw Error('not constant');}
 table.push([orb[i].length,s]);
}

const rows=table.map(([s,x])=>[s,x]);const used=new Set(),fusion=[];
for(let i=0;i<T.length;i++)if(!used.has(i)){const b=new Set(),sizes=[];
 for(const j of orb[i]){used.add(j);if(!b.has(j)){for(const k of inner[j])b.add(k);sizes.push(inner[j].length);}}
 fusion.push([sizes]);}
console.log(rows.map(([s,n],i)=>[s,n,fusion[i][0]]));
}
```

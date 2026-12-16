# Icosahedral face parity: exactly 16 adaptive or 19 fixed reads with two shared edge faults

This extends [Ramanujan's dodecahedral one-fault test](https://github.com/eliottcassidy2000/math/blob/3fabda3040b7e13dd3f03104d223459a472a2b18/research/ramanujan-dodecahedral-face-parity-nine-adaptive-eleven-fixed.md) and answers the 3-to-5 comparison in a different physical read model from the [independent merger-scale bank](https://github.com/eliottcassidy2000/math/commit/8a84f86fba0cdec22cdedfa5b81c7cb62f00b99b). Here a read is one named face parity, not a programmable pool or a multiplication product. A faulty edge toggles its two incident face reports; up to two distinct faulty edges are allowed, fixed before the reads. The ideal report is zero or a single unidentified antipodal face pair. The output is only clean versus broken.

## Shortcut criterion

Write the dual graph as X and the unread set as U. Let a,b be a candidate broken pair. Under up to e physical edge faults on either hypothesis, the two projected report classes for zero and {a,b} intersect iff
`min(d(a,b), d(a,U)+d(b,U)) <= 2e`, with infinite distance to the empty set. For specifically the all-zero observed transcript with clean zero faults, replace 2e by e.

Indeed a coincidence is a projected boundary of at most 2e edges, which can be partitioned into two sets of at most e. Identify all unread vertices with a single ground vertex. The projected pair is the boundary of a shortest path in the quotient, using ground if cheaper; the handshaking identity forces a connecting path if its endpoints have not coalesced. If both endpoints are unread the needed boundary is empty and the cost is zero. The same proof proves the all-zero claim without partitioning. These statements apply with no regularity assumption.

On an antipodal graph of diameter D satisfying d(a,x)+d(a*,x)=D at every x, the minimum over all antipodal pairs is D-diam(U) for nonempty U. For the lower bound, d(a,u)+d(a*,v)=D+d(a,u)-d(a,v) >= D-d(u,v). For equality take a=u from a diametral pair in U. Thus if 2e<D, a fixed bank may omit exactly those sets with diameter <=D-2e-1. The all-zero adaptive branch may omit only a set of diameter <=D-e-1. If 2e>=D, full reading fails. For disjoint bands with one broken band and the same total physical-fault budget, the fixed test applies to each band independently (all fault edges of a collision may occur in a single band). So G icosahedral bands need 19G fixed reads at e=2 and at least 15G reads along the all-zero adaptive path.

## Icosahedron

Its dual is the dodecahedral graph G(10,2). Its 20 vertices have unique antipodes at distance 5 and satisfy the complementary-distance identity above. The code below checks both assertions and enumerates that the largest diameter-two subset has size five. At e=2 this gives 19 fixed reads (any one face may be omitted), and an adaptive lower bound of 15 from the all-zero transcript. The 15th face does not suffice in the worst case: exact decision recursion gives 16, and replays the attaining policy against every distinct physical report word. The smaller platonic comparison is literal: the dodecahedron's dual has antipodal distance 3, enough for one shared edge fault, but not two. A pentagon's farthest sites are only distance 2; increasing perimeter from 3 to 5 alone does not correct one shared edge fault. Petersen's projective face model is a different carrier, not a regular icosahedron or a Collatz realization.

## Exact replay

A state keeps all compatible complete words of each class. A query intersects both classes with its bit and complement, and must succeed in both possible branches. A class-empty state is decided, and constant queries are unnecessary. The first face may be fixed by vertex transitivity of the dodecahedral graph. The diameter-two table is the independence-number recurrence on the graph connecting pairs farther than two. The heuristic query ordering is only for speed. No previously read face is queried. Run with Node.js:

```js
const N=20, edges=[];for(let i=0;i<10;i++){edges.push([i,(i+1)%10],[i,i+10],[i+10,10+(i+2)%10]);}
const d=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>i===j?0:99));for(const [i,j] of edges)d[i][j]=d[j][i]=1;for(let k=0;k<N;k++)for(let i=0;i<N;i++)for(let j=0;j<N;j++)d[i][j]=Math.min(d[i][j],d[i][k]+d[k][j]);
const D=Math.max(...d[0]), a=d.map(v=>v.indexOf(D));if(!d.every((v,i)=>v.filter(z=>z===D).length===1&&v.every((z,j)=>z+d[a[i]][j]===D)))throw Error('antipodes');
const cols=edges.map(([i,j])=>(1<<i)^(1<<j)), clean=new Set([0,...cols]);for(let i=0;i<cols.length;i++)for(let j=0;j<i;j++)clean.add(cols[i]^cols[j]);const dirty=new Set();for(let i=0;i<N;i++)if(i<a[i])for(const c of clean)dirty.add(c^(1<<i)^(1<<a[i]));

const full=(1<<N)-1, A=[...clean],B=[...dirty],S=[A,B].map(W=>Array.from({length:N},(_,i)=>W.reduce((x,w,j)=>x|((w>>i&1)?1n<<BigInt(j):0n),0n)));
const F=[A,B].map(W=>(1n<<BigInt(W.length))-1n), all=Array.from({length:N},(_,i)=>i);
const masks=new Uint8Array(1<<N);const incompat=d.map(v=>v.reduce((s,x,i)=>s|(x>2?1<<i:0),0));
for(let m=1;m<=full;m++){let b=m&-m,j=31-Math.clz32(b);masks[m]=Math.max(masks[m^b],1+masks[m&~(b|incompat[j])]);}
const memo=new Map();let calls=0;
function alive(Q,O,c0,c1,k){
 if(!c0||!c1)return true;if(!k)return false;
 if(O===0){let U=full^Q,n=0;for(let t=U;t;t&=t-1)n++;if(n-masks[U]>k)return false;}
const prev=memo.get(Q*1048576+O);if(prev&&prev[0]>=k)return false;if(prev&&prev[1]<=k)return true;
 calls++;const choices=[];
 for (const i of all){const b=1<<i;if((Q&b)||(Q===0&&i!==0))continue;
 const r=c0&S[0][i],t=c1&S[1][i],s=c0^r,u=c1^t;
 if((r===0n&&t===0n)||(s===0n&&u===0n))continue;
 const score=(r&&t?Math.min(r.toString(16).length,t.toString(16).length):0)+(s&&u?Math.min(s.toString(16).length,u.toString(16).length):0);
 choices.push([i,b,s,u,r,t,score]);
 }
 choices.sort((a,b)=>a[6]-b[6]);
 for(const [i,b,s,u,r,t] of choices){
  const zfirst=O===0||((s.toString(16).length+u.toString(16).length)>(r.toString(16).length+t.toString(16).length));
  if((zfirst?alive(Q|b,O,s,u,k-1)&&alive(Q|b,O|b,r,t,k-1):alive(Q|b,O|b,r,t,k-1)&&alive(Q|b,O,s,u,k-1))){memo.set(Q*1048576+O,[prev?.[0]??-1,k,i]);return true;}
 }
 memo.set(Q*1048576+O,[k,prev?.[1]??99,prev?.[2]??-1]);return false;
}
if(masks[full]!==5 || alive(0,0,...F,15) || !alive(0,0,...F,16))throw Error('budget');
function replay(w,label){let Q=0,O=0,c0=F[0],c1=F[1],n=0;while(c0&&c1){let p=memo.get(Q*1048576+O);if(!p||p[1]>16-n)throw Error('certificate');const i=p[2], b=1<<i;if(Q&b)throw Error('reread');Q|=b;n++;if(w&b){O|=b;c0&=S[0][i];c1&=S[1][i];}else{c0&=~S[0][i];c1&=~S[1][i];}}if((label===0?!c0:!c1)||n>16)throw Error('misclassified');return n;}
const worst=Math.max(...A.map(w=>replay(w,0)),...B.map(w=>replay(w,1)));
if(A.length!==466||B.length!==3730||worst!==16)throw Error('census');
console.log({clean:A.length,broken:B.length,worst,calls,states:memo.size});

```

Expected: 466 clean words, 3730 broken words, worst depth 16. The 3-to-5 threshold here is an antipodal distance against twice the shared edge-fault budget. It does not identify Pythagorean trees with a Moore graph, assert any infinite Collatz behavior, or furnish literal cells for the signed multiplication-square model.

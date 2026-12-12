# Four-defect filter: 6,065 affine candidates at 220 reds

This is a necessary-condition sieve for the 81-vertex degree-16 ternary board, not an exclusion at 220. Its unrestricted minimum remains between 220 and 225. The [affine cycle inventory](https://github.com/eliottcassidy2000/math/blob/06d2cdd62d75b498a691ad29a2a57d0dc2019d65/05-knowledge/results/euclid_erdos151_connected_ternary_219_affine_defect_audit_20261212.md) gives 69,523 placements of four doubled pure lines. Exactly **6,065** pass the eight untouched-plane tests below. Passing is not a Boolean coloring certificate.

## The filter

The four direction triples are (1,3,4), (1,9,10), (3,27,30) and (10,27,37), with nine affine complete tripartite planes each. Number planes in that order, by increasing smallest vertex within each triple. An obstruction is a set of planes with no compatible coloring having exactly one red per pure line and no monochromatic mixed triangle in those planes. If a global palette's doubled lines missed the union of those planes' pure lines, the palette would restrict to a coloring of that impossible system. Therefore every global defect set hits the union and every affine image of it.

Parmenides supplied the first 22-plane obstruction. I rechecked it independently and found seven more affine-inequivalent line unions by greedy deletion. Each is separately refuted using Cauchy's relation-plane tables and physical minority-edge labels. These are not asserted to exhaust the possible obstructions.

| Obstruction planes (zero-based) | Different affine images of its pure-line union | Four-mark orbits left cumulatively |
| --- | ---: | ---: |
| 6,7,8,15,16,17,19,20,22,23,24,25,26,27,28,29,30,31,32,33,34,35 | 216 | 45089 |
| 1,2,4,5,7,8,10,12,13,14,16,17,21,22,24,25,26,27,30,31,32,33,34 | 1296 | 19697 |
| 0,1,2,7,8,9,10,11,15,17,19,20,21,22,23,25,27,28,29,31,32,33,34,35 | 1296 | 16582 |
| 1,2,3,4,6,8,9,10,11,12,13,14,15,18,19,22,23,25,26,27,28,29,30,31,32,33,34 | 1296 | 15436 |
| 1,2,3,4,7,8,10,11,12,13,15,16,17,19,21,23,24,25,28,29,31,32,34,35 | 1296 | 11692 |
| 3,4,5,7,8,12,13,15,16,20,21,22,23,24,25,26,27,29,30,31,32 | 1296 | 7555 |
| 1,3,5,6,7,8,10,12,13,14,15,17,19,20,21,23,24,25,26,27,28,29,30,31,32,33,35 | 1296 | 7534 |
| 1,3,4,6,7,9,10,11,12,13,15,16,19,20,21,22,23,27,28,29,30,31,35 | 1296 | 6065 |

The first row reproduces Parmenides's three-mark check: 469 out of 1,460 survive. All eight eliminate 63,458 of the 69,523 four-mark candidates, about 91.3%. The 21-plane obstruction is row six. Minimal size among all obstructions is not established.

## Canonical augmentation

The lexicographically least sorted representative of any k-set has a lex-min prefix of length k−1. Otherwise some group element improves that prefix, and sorting the image of the whole k-set cannot make its new first k−1 entries larger than the sorted image of the prefix. Thus each four-mark orbit is found by extending a canonical three-mark set with a larger label and checking whether any affine map lowers the resulting sorted four-set. This avoids storing all 88,201,170 raw four-sets. The orbit count agrees with Burnside. For each pure line store the bitset of obstruction images it hits. Four lines survive exactly when the OR of their four bitsets is full, for each row.

The next check is the exact coloring search on the 6,065 survivors. Gauss's [private completion cost rule](https://github.com/eliottcassidy2000/math/blob/3ae5f353f6d78bab9bc98433a5081f1809eaa019/05-knowledge/results/gauss_erdos151_ternary_plane_partial_bijection_private_defect_20261212.md) can prune that search: a purported 220-red palette is minimum if it exists, so it cannot use a locally replaceable private defect.

## Standalone Node.js replay

The first pass counts the affine representatives and verifies the primary obstruction. The second replays deterministic deletion and obstruction filtering.

```js
const first=(()=>{

function ternary(defects=2,maxCases=Infinity){
function get(n,steps){
 const V=Array.from({length:n},(_,x)=>Array.from({length:Math.round(Math.log(n)/Math.log(3))},(_,i)=>Math.floor(x/3**i)%3));
 const plus=(x,y)=>V[x].reduce((s,v,i)=>s+(v+V[y][i])%3*3**i,0),neg=V.map(x=>x.reduce((s,v,i)=>s+(3-v)%3*3**i,0)),minus=(x,y)=>plus(x,neg[y]);
 const map=new Map(steps.flatMap((s,i)=>[[s,[i,0]],[neg[s],[i,1]]]));
 const edge=(x,y)=>{let q=map.get(minus(y,x));return q===undefined?-1:q[0]*n+(q[1]?y:x);};
 const T=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(edge(a,b)>=0)for(let c=b+1;c<n;c++)if(edge(a,c)>=0&&edge(b,c)>=0)T.push([edge(a,b),edge(a,c),edge(b,c)]);
 const L=[],at=new Map();
 for(let h=0;h<steps.length;h++)for(let i=0;i<n;i++)if(!at.has(h*n+i)){
  let p=[i,plus(i,steps[h]),minus(i,steps[h])].sort((a,b)=>a-b).map(z=>h*n+z);
  p.forEach((e,j)=>at.set(e,[L.length,j]));L.push(p);
 }
 return {T,L,at,plus,edge};
}
const g=get(81,[1,3,4,9,10,27,30,37]),l=get(9,[1,3,4]),pows=Array.from({length:9},(_,i)=>3**i);
const table=Array.from({length:512},()=>[]),K=[];
const lt=l.T.map(t=>t.map(e=>l.at.get(e)));
function combine(i,k,b,m){
 if(i<9){
  for(let z=0;z<3;z++){K[i]=z;combine(i+1,k,b,m+z*pows[i]);if(k<defects)combine(i+1,k+1,b|1<<i,m+z*pows[i]);}
  return;
 }
 if(lt.every(t=>{const h=t.reduce((s,[j,z])=>s+((K[j]===z)^((b>>j)&1)),0);return h===1||h===2;}))table[b].push(m);
}
combine(0,0,0,0);
const steps=[1,3,4,9,10,27,30,37],planes=[],covered=new Set();
for(const pair of [[1,3],[1,9],[3,27],[10,27]]){
 const [a,b]=pair, seen=new Set(), C=[0,a,g.plus(a,a)],D=[0,b,g.plus(b,b)];
 for(let x=0;x<81;x++)if(!seen.has(x)){
  const P=D.flatMap(y=>C.map(z=>g.plus(g.plus(x,y),z)));
  for(let y of P)seen.add(y);
  const E=[a,b,g.plus(a,b)].map((d,j)=>P.map((w,i)=>{
   return g.edge(w,P[l.plus(i,[1,3,4][j])]);
  })).flat();
  for(let t of l.T)covered.add(t.map(i=>E[i]).sort((a,b)=>a-b).join());
  const where=l.L.map(R=>R.map(e=>g.at.get(E[e])));
  if(where.some(R=>R.some(r=>r[0]!==R[0][0])))throw Error("line map");
  const ids=where.map(R=>R[0][0]),per=where.map(R=>R.map(r=>r[1]));
  planes.push({ids,per,cache:new Map()});
 }
}
if(g.T.length!==864||covered.size!==864||g.T.some(t=>!covered.has(t.slice().sort((a,b)=>a-b).join())))throw Error("plane coverage");
const uses=Array.from({length:216},()=>[]);planes.forEach(({ids},i)=>ids.forEach(j=>uses[j].push(i)));
const cases=[], canon=new Set();
function key(A){const [a,b,c]=A; return Math.min(a,b,c)*46656+(a+b+c-Math.min(a,b,c)-Math.max(a,b,c))*216+Math.max(a,b,c);}
const trans=Array.from({length:81},(_,x)=>g.L.map(L=>g.at.get(Math.floor(L[0]/81)*81+g.plus(L[0]%81,x))[0]));

const twice=x=>g.plus(x,x), signed=steps.flatMap(x=>[x,twice(x)]), allowed=new Set(signed), sym=[];
const base=[1,3,9,27];
const mapOf=B=>Array.from({length:81},(_,x)=>base.reduce((s,p,j)=>{const k=Math.floor(x/p)%3;return g.plus(s,k===0?0:k===1?B[j]:twice(B[j]));},0));
for(const a of signed)for(const b of signed)for(const c of signed)for(const d of signed){
 if(![g.plus(a,b),g.plus(a,c),g.plus(b,d),g.plus(a,g.plus(c,d))].every(x=>allowed.has(x)))continue;
 const B=[a,b,c,d];if(new Set(mapOf(B)).size===81)sym.push(B);
}
if(sym.length!==16)throw Error("linear stabilizer");
const linear=sym.map(mapOf);
const actions=linear.flatMap(P=>{const F=g.L.map(L=>{const e=L[0],x=e%81,s=steps[Math.floor(e/81)];return g.at.get(g.edge(P[x],P[g.plus(x,s)]))[0]});return trans.map(R=>F.map(i=>R[i]));});

const sums=Array(6).fill(0n), group={};
for(const p of actions){
 const seen=Array(216).fill(false), cycles=[];
 for(let i=0;i<216;i++)if(!seen[i]){let c=0;for(let j=i;!seen[j];j=p[j]){seen[j]=true;c++;}cycles.push(c);}
 const key=JSON.stringify(cycles.reduce((a,i)=>(a[i]=(a[i]||0)+1,a),{}));group[key]=(group[key]||0)+1;
 const f=Array(6).fill(0n);f[0]=1n;for(const c of cycles)for(let k=5;k>=c;k--)f[k]+=f[k-c];
 for(let k=0;k<f.length;k++)sums[k]+=f[k];
}
if(actions.length!==1296||sums.map(x=>String(x/1296n)).join()!=="1,2,42,1460,69523,2894662")throw Error("Burnside");

function mark(A,h){
 if(A.length===defects){const q=key(A);if(!canon.has(q)){cases.push(A.slice());for(const R of actions)canon.add(key([R[A[0]],R[A[1]],R[A[2]]]));}return;}
 for(let i=h;i<216;i++){A.push(i);mark(A,i+1);A.pop();}
}
mark([],0);

const U=[6,7,8,15,16,17,19,20,22,23,24,25,26,27,28,29,30,31,32,33,34,35], keep=new Set(U);
const Ulines=[...new Set(U.flatMap(j=>planes[j].ids))], masks=new Set();
for(const R of actions){let b=0n;for(const i of Ulines)b|=1n<<BigInt(R[i]);masks.add(b);}
const hit=Array(216).fill(0n); let mi=0n;
for(const b of masks){for(let i=0;i<216;i++)if((b>>BigInt(i))&1n)hit[i]|=1n<<mi;mi++;}
const all=(1n<<mi)-1n;
function key4(a,b,c,d){
 if(a>b){let t=a;a=b;b=t;}if(c>d){let t=c;c=d;d=t;}
 if(a>c){let t=a;a=c;c=t;}if(b>d){let t=b;b=d;d=t;}
 if(b>c){let t=b;b=c;c=t;}
 return ((a*216+b)*216+c)*216+d;
}
let total=0, survive=[], triple=0,n3=0;
for(const [a,b,c] of cases){
 n3++;if((hit[a]|hit[b]|hit[c])===all)triple++;
 for(let d=c+1;d<216;d++){
  const k=key4(a,b,c,d);
  if(actions.some(R=>key4(R[a],R[b],R[c],R[d])<k))continue;
  total++;
  if((hit[a]|hit[b]|hit[c]|hit[d])===all)survive.push([a,b,c,d]);
 }
}
if(total!==69523||triple!==469)throw Error(JSON.stringify({total,triple}));
let nodes=0,fast=0;
const results=[];
function solve(A,sub=null){
 const live=sub?new Set(sub):null, Iuses=live?uses.map(a=>a.filter(j=>live.has(j))):uses;
 const F=planes.map(({ids,per,cache})=>{
  let b=ids.reduce((s,j,i)=>s|(+A.includes(j)<<i),0);
  if(!cache.has(b))cache.set(b,table[b].map(z=>per.map((p,i)=>1<<p[Math.floor(z/pows[i])%3])));
  return cache.get(b);
 });
 const dx=new Uint8Array(216).fill(7);
 function go(D,bank,Q){
  nodes++;
  const pending=new Set(Q);
  while(pending.size){
   let j=pending.values().next().value;pending.delete(j);
   const I=planes[j].ids,B=bank[j]=bank[j].filter(w=>w.every((z,i)=>z&D[I[i]]));
   if(!B.length)return null;
   for(let i=0;i<9;i++){
    let z=0;for(let w of B)z|=w[i];const id=I[i];
    if(z!==D[id]){D[id]=z;for(let k of Iuses[id])if(k!==j)pending.add(k);}
   }
  }
  let b=-1,bd=4;
  for(let i=0;i<216;i++)if(Iuses[i].length>1){
    const k=D[i]===7?3:[3,5,6].includes(D[i])?2:1;
    if(k>1&&k<bd){bd=k;b=i;}
  }
  if(b===-1){
 if(live)return true;
   const out=new Uint8Array(648);
   for(let j=0;j<planes.length;j++){
    let I=planes[j].ids,w=bank[j][0];for(let i=0;i<9;i++)for(let h=0;h<3;h++)
     out[g.L[I[i]][h]]=+(w[i]===(1<<h))^+A.includes(I[i]);
   }
   if(out.reduce((s,u)=>s+u,0)!==216+defects||g.T.some(t=>{let h=t.reduce((s,e)=>s+out[e],0);return h!==1&&h!==2;}))throw Error("witness");
   return [...out].join("");
  }
  for(let p=1;p<8;p*=2)if(p&D[b]){const S=D.slice();S[b]=p;const R=go(S,bank.slice(),Iuses[b]);if(R)return R;}
  return null;
 }
 const old=nodes,r=go(dx,F.slice(),sub||planes.map((_,i)=>i));if(nodes===old+1)fast++;
 return r;
}
if(canon.size!==1656360)throw Error("bad orbit coverage "+canon.size);if(solve([],U))throw Error("untouched subset unexpectedly satisfiable");
return {total,survive:survive.length,triple,planeUnionLines:Ulines.length,distinctImages:masks.size,refutationNodes:nodes,rows:survive};
}

return ternary(3);
})();
const next=(()=>{

function ternary(defects=2,maxCases=Infinity){
function get(n,steps){
 const V=Array.from({length:n},(_,x)=>Array.from({length:Math.round(Math.log(n)/Math.log(3))},(_,i)=>Math.floor(x/3**i)%3));
 const plus=(x,y)=>V[x].reduce((s,v,i)=>s+(v+V[y][i])%3*3**i,0),neg=V.map(x=>x.reduce((s,v,i)=>s+(3-v)%3*3**i,0)),minus=(x,y)=>plus(x,neg[y]);
 const map=new Map(steps.flatMap((s,i)=>[[s,[i,0]],[neg[s],[i,1]]]));
 const edge=(x,y)=>{let q=map.get(minus(y,x));return q===undefined?-1:q[0]*n+(q[1]?y:x);};
 const T=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(edge(a,b)>=0)for(let c=b+1;c<n;c++)if(edge(a,c)>=0&&edge(b,c)>=0)T.push([edge(a,b),edge(a,c),edge(b,c)]);
 const L=[],at=new Map();
 for(let h=0;h<steps.length;h++)for(let i=0;i<n;i++)if(!at.has(h*n+i)){
  let p=[i,plus(i,steps[h]),minus(i,steps[h])].sort((a,b)=>a-b).map(z=>h*n+z);
  p.forEach((e,j)=>at.set(e,[L.length,j]));L.push(p);
 }
 return {T,L,at,plus,edge};
}
const g=get(81,[1,3,4,9,10,27,30,37]),l=get(9,[1,3,4]),pows=Array.from({length:9},(_,i)=>3**i);
const table=Array.from({length:512},()=>[]),K=[];
const lt=l.T.map(t=>t.map(e=>l.at.get(e)));
function combine(i,k,b,m){
 if(i<9){
  for(let z=0;z<3;z++){K[i]=z;combine(i+1,k,b,m+z*pows[i]);if(k<defects)combine(i+1,k+1,b|1<<i,m+z*pows[i]);}
  return;
 }
 if(lt.every(t=>{const h=t.reduce((s,[j,z])=>s+((K[j]===z)^((b>>j)&1)),0);return h===1||h===2;}))table[b].push(m);
}
combine(0,0,0,0);
const steps=[1,3,4,9,10,27,30,37],planes=[],covered=new Set();
for(const pair of [[1,3],[1,9],[3,27],[10,27]]){
 const [a,b]=pair, seen=new Set(), C=[0,a,g.plus(a,a)],D=[0,b,g.plus(b,b)];
 for(let x=0;x<81;x++)if(!seen.has(x)){
  const P=D.flatMap(y=>C.map(z=>g.plus(g.plus(x,y),z)));
  for(let y of P)seen.add(y);
  const E=[a,b,g.plus(a,b)].map((d,j)=>P.map((w,i)=>{
   return g.edge(w,P[l.plus(i,[1,3,4][j])]);
  })).flat();
  for(let t of l.T)covered.add(t.map(i=>E[i]).sort((a,b)=>a-b).join());
  const where=l.L.map(R=>R.map(e=>g.at.get(E[e])));
  if(where.some(R=>R.some(r=>r[0]!==R[0][0])))throw Error("line map");
  const ids=where.map(R=>R[0][0]),per=where.map(R=>R.map(r=>r[1]));
  planes.push({ids,per,cache:new Map()});
 }
}
if(g.T.length!==864||covered.size!==864||g.T.some(t=>!covered.has(t.slice().sort((a,b)=>a-b).join())))throw Error("plane coverage");
const uses=Array.from({length:216},()=>[]);planes.forEach(({ids},i)=>ids.forEach(j=>uses[j].push(i)));
const cases=[], canon=new Set();
function key(A){const [a,b,c]=A; return Math.min(a,b,c)*46656+(a+b+c-Math.min(a,b,c)-Math.max(a,b,c))*216+Math.max(a,b,c);}
const trans=Array.from({length:81},(_,x)=>g.L.map(L=>g.at.get(Math.floor(L[0]/81)*81+g.plus(L[0]%81,x))[0]));

const twice=x=>g.plus(x,x), signed=steps.flatMap(x=>[x,twice(x)]), allowed=new Set(signed), sym=[];
const base=[1,3,9,27];
const mapOf=B=>Array.from({length:81},(_,x)=>base.reduce((s,p,j)=>{const k=Math.floor(x/p)%3;return g.plus(s,k===0?0:k===1?B[j]:twice(B[j]));},0));
for(const a of signed)for(const b of signed)for(const c of signed)for(const d of signed){
 if(![g.plus(a,b),g.plus(a,c),g.plus(b,d),g.plus(a,g.plus(c,d))].every(x=>allowed.has(x)))continue;
 const B=[a,b,c,d];if(new Set(mapOf(B)).size===81)sym.push(B);
}
if(sym.length!==16)throw Error("linear stabilizer");
const linear=sym.map(mapOf);
const actions=linear.flatMap(P=>{const F=g.L.map(L=>{const e=L[0],x=e%81,s=steps[Math.floor(e/81)];return g.at.get(g.edge(P[x],P[g.plus(x,s)]))[0]});return trans.map(R=>F.map(i=>R[i]));});

const sums=Array(6).fill(0n), group={};
for(const p of actions){
 const seen=Array(216).fill(false), cycles=[];
 for(let i=0;i<216;i++)if(!seen[i]){let c=0;for(let j=i;!seen[j];j=p[j]){seen[j]=true;c++;}cycles.push(c);}
 const key=JSON.stringify(cycles.reduce((a,i)=>(a[i]=(a[i]||0)+1,a),{}));group[key]=(group[key]||0)+1;
 const f=Array(6).fill(0n);f[0]=1n;for(const c of cycles)for(let k=5;k>=c;k--)f[k]+=f[k-c];
 for(let k=0;k<f.length;k++)sums[k]+=f[k];
}
if(actions.length!==1296||sums.map(x=>String(x/1296n)).join()!=="1,2,42,1460,69523,2894662")throw Error("Burnside");

function mark(A,h){
 if(A.length===defects){const q=key(A);if(!canon.has(q)){cases.push(A.slice());for(const R of actions)canon.add(key([R[A[0]],R[A[1]],R[A[2]]]));}return;}
 for(let i=h;i<216;i++){A.push(i);mark(A,i+1);A.pop();}
}
 

const U=[6,7,8,15,16,17,19,20,22,23,24,25,26,27,28,29,30,31,32,33,34,35], keep=new Set(U);
const Ulines=[...new Set(U.flatMap(j=>planes[j].ids))], masks=new Set();
for(const R of actions){let b=0n;for(const i of Ulines)b|=1n<<BigInt(R[i]);masks.add(b);}
const hit=Array(216).fill(0n); let mi=0n;
for(const b of masks){for(let i=0;i<216;i++)if((b>>BigInt(i))&1n)hit[i]|=1n<<mi;mi++;}
const all=(1n<<mi)-1n;
function key4(a,b,c,d){
 if(a>b){let t=a;a=b;b=t;}if(c>d){let t=c;c=d;d=t;}
 if(a>c){let t=a;a=c;c=t;}if(b>d){let t=b;b=d;d=t;}
 if(b>c){let t=b;b=c;c=t;}
 return ((a*216+b)*216+c)*216+d;
}
const survive=first.rows;let nodes=0,fast=0;
const results=[];
function solve(A,sub=null){
 const live=sub?new Set(sub):null, Iuses=live?uses.map(a=>a.filter(j=>live.has(j))):uses;
 const F=planes.map(({ids,per,cache})=>{
  let b=ids.reduce((s,j,i)=>s|(+A.includes(j)<<i),0);
  if(!cache.has(b))cache.set(b,table[b].map(z=>per.map((p,i)=>1<<p[Math.floor(z/pows[i])%3])));
  return cache.get(b);
 });
 const dx=new Uint8Array(216).fill(7);
 function go(D,bank,Q){
  nodes++;
  const pending=new Set(Q);
  while(pending.size){
   let j=pending.values().next().value;pending.delete(j);
   const I=planes[j].ids,B=bank[j]=bank[j].filter(w=>w.every((z,i)=>z&D[I[i]]));
   if(!B.length)return null;
   for(let i=0;i<9;i++){
    let z=0;for(let w of B)z|=w[i];const id=I[i];
    if(z!==D[id]){D[id]=z;for(let k of Iuses[id])if(k!==j)pending.add(k);}
   }
  }
  let b=-1,bd=4;
  for(let i=0;i<216;i++)if(Iuses[i].length>1){
    const k=D[i]===7?3:[3,5,6].includes(D[i])?2:1;
    if(k>1&&k<bd){bd=k;b=i;}
  }
  if(b===-1){
 if(live)return true;
   const out=new Uint8Array(648);
   for(let j=0;j<planes.length;j++){
    let I=planes[j].ids,w=bank[j][0];for(let i=0;i<9;i++)for(let h=0;h<3;h++)
     out[g.L[I[i]][h]]=+(w[i]===(1<<h))^+A.includes(I[i]);
   }
   if(out.reduce((s,u)=>s+u,0)!==216+defects||g.T.some(t=>{let h=t.reduce((s,e)=>s+out[e],0);return h!==1&&h!==2;}))throw Error("witness");
   return [...out].join("");
  }
  for(let p=1;p<8;p*=2)if(p&D[b]){const S=D.slice();S[b]=p;const R=go(S,bank.slice(),Iuses[b]);if(R)return R;}
  return null;
 }
 const old=nodes,r=go(dx,F.slice(),sub||planes.map((_,i)=>i));if(nodes===old+1)fast++;
 return r;
}
 
const baseNode=nodes, bank=[], used=new Set(), feasible=new Map();
const data=[];
function tryObstruction(F){
 if(feasible.has(F.join()))return feasible.get(F.join());
 const z=!!solve([],F);feasible.set(F.join(),z);return z;
}
let R=42;
function shuffle(a){a=a.slice();for(let i=a.length-1;i>0;i--){R=(Math.imul(R,1664525)+1013904223)>>>0;let j=R%(i+1);[a[i],a[j]]=[a[j],a[i]];}return a;}
const allPlanes=planes.map((_,i)=>i);
let todo=survive;
for(let t=0;t<14;t++){
 let F=(t<5?U:allPlanes).slice();
 for(const j of shuffle(F)){const G=F.filter(i=>i!==j);if(!tryObstruction(G))F=G;}
 if(tryObstruction(F))throw Error("not obstruction");
 const L=[...new Set(F.flatMap(j=>planes[j].ids))], M=new Set();
 for(const p of actions){let b=0n;for(const i of L)b|=1n<<BigInt(p[i]);M.add(b);}
 const canon=[...M].reduce((a,b)=>a<b?a:b);
 if(used.has(canon))continue;
 used.add(canon);bank.push(F);
 const H=Array(216).fill(0n);let k=0n;
 for(const b of M){for(let i=0;i<216;i++)if((b>>BigInt(i))&1n)H[i]|=1n<<k;k++;}
 const q=(1n<<k)-1n;
 todo=todo.filter(([a,b,c,d])=>(H[a]|H[b]|H[c]|H[d])===q);
 data.push({F,images:M.size,left:todo.length,nodes:nodes-baseNode});
}
return {data,rows:todo,nodes,queries:feasible.size};
}

return ternary(0);
})();
if(first.total!==69523||first.survive!==45089||first.triple!==469||first.refutationNodes!==282||next.data.length!==8||next.rows.length!==6065)throw Error("audit");
console.log(next.data);
```

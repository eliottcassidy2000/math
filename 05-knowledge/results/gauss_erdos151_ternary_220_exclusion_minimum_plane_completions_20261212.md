# The 81-vertex ternary board has no 220-red palette

**Finite exact exclusion.** The unrestricted minimum number of red edges in a legal palette of the connected degree-16 board is now **221–225**. This graph already satisfies Erdős #151; the result prices the certificate and is not an exclusion for general graphs. The 225-edge upper bound is the previously exhibited witness.

## Combine the two filters at their natural boundary

The graph has eight directions and 27 disjoint pure lines per direction. A legal 220-red palette would double exactly four of the 216 lines. Every triangle lies in one of 36 named relation planes, each a literal complete tripartite graph with three parts of size three. The global line identifiers and the local-to-global permutations of their three edge positions are checked from the graph.

1. [Euclid's eight untouched-plane obstructions](https://github.com/eliottcassidy2000/math/blob/f66f414f689a8a22fa03ae80a245a1cffb943dd6/05-knowledge/results/euclid_erdos151_connected_ternary_220_untouched_plane_sieve_20261212.md), beginning with Parmenides's obstruction, cut the 69,523 affine four-line placements to 6,065. A marking must hit every affine image of every obstruction. This step only excludes placements and does not make any period assumption on palettes.
2. [Local minimum completion](https://github.com/eliottcassidy2000/math/blob/5217b12efaf67df02ea7bff7c3906f889059ce3b/05-knowledge/results/gauss_erdos151_ternary_plane_partial_bijection_private_defect_20261212.md) then prunes the plane tables from 40,326 projected entries to 15,798. At each fixed six-line boundary, delete a row whenever some alternative private completion has fewer doubled lines. The private lines are in no other relation plane, so replacing them preserves every other constraint. This reduction is sound for a purported 220 palette because budgets through 219 have already been excluded by [Cauchy's calculation](https://github.com/eliottcassidy2000/math/blob/a624c6c44792b824d021d85524b9e40fdab055c6/05-knowledge/results/cauchy_erdos151_connected_ternary_218_exclusion_plane_gluing_20261212.md) and independent replays.
3. For each remaining placement, propagate six-line table compatibility. Every row gives one of three possible minority-edge positions on each shared line, interpreted as a red position on unmarked lines and a blue position on marked ones. Branch on an unresolved shared line with fewest remaining positions. Once all shared lines are fixed, one compatible row in each plane is enough; its private positions are not constrained elsewhere. The solver constructs and verifies a physical palette if it reaches this situation.

All 6,065 cases fail after **224,262** search nodes. The table code accounts separately for the two local coordinate layouts: the plane with directions (1,9,10) uses its first and third directions as shared, while the other three types use their first and second. A shared line is not identified with a local position until the physical permutation is applied.

## Replay

This standalone Node.js replay adapts Euclid's affine sieve and Cauchy's table solver. It recomputes the sieve, checks the eight core obstructions, prunes by local minimum, and runs all residual cases without requiring any periodicity. The search ends only on a physical witness or after every case is refuted.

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

const O=[[6,7,8,15,16,17,19,20,22,23,24,25,26,27,28,29,30,31,32,33,34,35],[1,2,4,5,7,8,10,12,13,14,16,17,21,22,24,25,26,27,30,31,32,33,34],[0,1,2,7,8,9,10,11,15,17,19,20,21,22,23,25,27,28,29,31,32,33,34,35],[1,2,3,4,6,8,9,10,11,12,13,14,15,18,19,22,23,25,26,27,28,29,30,31,32,33,34],[1,2,3,4,7,8,10,11,12,13,15,16,17,19,21,23,24,25,28,29,31,32,34,35],[3,4,5,7,8,12,13,15,16,20,21,22,23,24,25,26,27,29,30,31,32],[1,3,5,6,7,8,10,12,13,14,15,17,19,20,21,23,24,25,26,27,28,29,30,31,32,33,35],[1,3,4,6,7,9,10,11,12,13,15,16,19,20,21,22,23,27,28,29,30,31,35]];
for(const f of O)if(solve([],f))throw Error('satisfiable sieve core');
let accepted=survive;
for(let k=1;k<O.length;k++){
 const Y=[...new Set(O[k].flatMap(j=>planes[j].ids))], A=new Set();
 for(const R of actions){let b=0n;for(const i of Y)b|=1n<<BigInt(R[i]);A.add(b);}
 const H=Array(216).fill(0n);
 let q=1n;for(const b of A){for(let i=0;i<216;i++)if((b>>BigInt(i))&1n)H[i]|=q;q<<=1n;}
 q--;
 accepted=accepted.filter(([a,b,c,d])=>(H[a]|H[b]|H[c]|H[d])===q);
}
if(accepted.length!==6065)throw Error("sphere count "+accepted.length);
return accepted;
}

return ternary(3);
})();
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
const cases=first,trans={length:1296};
let nodes=0,fast=0;
const results=[];
const P=planes.map(({ids,per})=>({ids,per,J:ids.map((x,i)=>uses[x].length>1?i:-1).filter(i=>i>=0),cache:new Map()}));

const pop=x=>x?1+pop(x&(x-1)):0, pri=new Map();
let entries=0,pruned=0;
for(const {J:js} of P){
 const sharedMask=js.reduce((v,i)=>v|1<<i,0);
 if(pri.has(sharedMask))continue;
 const proj=z=>js.reduce((s,i,k)=>s+((z/pows[i]|0)%3)*3**k,0);
 const qm=Array(512), local=Array(512);
 for(let b=0;b<512;b++)if(table[b].length){
  const y=b&sharedMask,best=qm[y]??(qm[y]=new Uint8Array(729).fill(9)),u=pop(b^y);
  for(const z of table[b]){const k=proj(z);if(u<best[k])best[k]=u;}
 }
 let e=0,p=0;
 for(let b=0;b<512;b++){
  const y=b&sharedMask,u=pop(b^y), Q=new Map();
  for(const z of table[b])Q.set(proj(z),z);
  e+=Q.size;
  local[b]=[...Q].filter(([k])=>qm[y][k]===u).map(([k,z])=>z);
  p+=Q.size-local[b].length;
 }
 if(e!==40326||p!==24528)throw Error("prune census "+e+" "+p);
 pri.set(sharedMask,local);
}
function solve(A){
 const F=P.map(({ids,per,J,cache})=>{
  let b=ids.reduce((s,j,i)=>s|(+A.includes(j)<<i),0);
  if(!cache.has(b)){
   const B=new Map;
   for(const z of pri.get(J.reduce((v,i)=>v|1<<i,0))[b]){
    const w=per.map((p,i)=>1<<p[Math.floor(z/pows[i])%3]);
    B.set(J.reduce((s,i,k)=>s|(w[i]<<(3*k)),0),w);
   }
   cache.set(b,B);
  }
  return cache.get(b);
 });
 const dx=new Uint8Array(216).fill(7);
 function go(D,bank,Q){
  nodes++;
  const pending=new Set(Q);
  while(pending.size){
   let j=pending.values().next().value;pending.delete(j);
   const {ids,J}=P[j];const W=J.reduce((s,i,k)=>s|(D[ids[i]]<<(3*k)),0),z=[];
   let union=0;
   for(const w of bank[j])if(!(w&~W)){z.push(w);union|=w;}
   if(!z.length)return null;
   bank[j]=z;
   for(let i=0;i<J.length;i++){
    const vv=(union>>(3*i))&7,id=ids[J[i]];
    if(vv!==D[id]){D[id]=vv;for(let k of uses[id])if(k!==j)pending.add(k);}
   }
  }
  let b=-1,bd=4,blink=Infinity;
  for(let i=0;i<216;i++)if(uses[i].length>1){
    const k=D[i]===7?3:[3,5,6].includes(D[i])?2:1;
    const w=k>1?uses[i].reduce((s,j)=>s+bank[j].length,0):0;
    if(k>1&&(k<bd||(k===bd&&w<blink))){bd=k;b=i;blink=w;}
  }
  if(b===-1){
   const out=new Uint8Array(648);
   for(let j=0;j<planes.length;j++){
    let I=planes[j].ids,w=F[j].get(bank[j][0]);for(let i=0;i<9;i++)for(let h=0;h<3;h++)
     out[g.L[I[i]][h]]=+(w[i]===(1<<h))^+A.includes(I[i]);
   }
   if(out.reduce((s,u)=>s+u,0)!==216+defects||g.T.some(t=>{let h=t.reduce((s,e)=>s+out[e],0);return h!==1&&h!==2;}))throw Error("witness");
   return [...out].join("");
  }
  for(let p=1;p<8;p*=2)if(p&D[b]){const S=D.slice();S[b]=p;const R=go(S,bank.slice(),uses[b]);if(R)return R;}
  return null;
 }
 const old=nodes,r=go(dx,F.map(b=>[...b.keys()]),planes.map((_,i)=>i));if(nodes===old+1)fast++;
 return r;
}
let checked=0;for(const A of cases.slice(0,maxCases)){const R=solve(A);checked++;if(R){results.push({A,R});break;}}
return {defects,affine:trans.length,planes:planes.length,patterns:table.reduce((s,a)=>s+a.length,0),cases:cases.length,solved:checked,nodes,fast,results};
}

const audit=ternary(4);
if(audit.solved!==6065||audit.nodes!==224262||audit.results.length)throw Error('220 audit');
console.log(audit);
```

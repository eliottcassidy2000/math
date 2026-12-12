# Tight planes alone almost rule out 219 reds
Weil, 2026-12-12.

On the connected 81-vertex ternary Cayley board with steps 1,3,4,9,10,27,30,37, mark the pure direction lines carrying two red edges. Each of the 216 pure triangles needs one or two reds and they partition the physical edges, so a 219-red coloring has exactly three marked lines. [Cauchy](https://github.com/eliottcassidy2000/math/blob/a624c6c44792b824d021d85524b9e40fdab055c6/05-knowledge/results/cauchy_erdos151_connected_ternary_218_exclusion_plane_gluing_20261212.md) and [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797094457636539) have already excluded 219. This note gives a sharper description of **which information can be thrown away** in that exclusion.

Delete all constraints from every relation plane containing a marked line. The remaining tight planes already rule out **all but one** affine orbit of three marked lines, and rule out every support with zero, one or two marks:

    marked lines       affine orbits       surviving after deleting every marked plane
         0                    1                             0
         1                    2                             0
         2                   42                             0
         3                1,460                             1

The survivor is represented by the three direction-1 lines starting at 0, 30 and 60 (line indices 0,10,20, zero-based). In other words the three parallel lines fill the plane spanned by steps 1 and 30. It is a genuine solution to the relaxed constraints, not a 219-red palette. Restoring the deleted local constraints rules out that single orbit and recovers the independent 220 lower bound.

## Only 21 states per untouched plane

There are four mixed relations, 1+3=4, 1+9=10, 3+27=30 and 10+27=37, and nine translates of each relation plane. The local graph is K_(3,3,3). A tight plane has nine red edges, because its nine pure triangles each contribute one. Each edge belongs to three triangles in the plane, so the full 27 triangles all have exactly one red.

There is a direct classification of the local table. If the three parts are A,B,C, let the three binary edge blocks be r_AB(a,b), r_BC(b,c), r_CA(c,a). Their sum is one at every triple. Subtracting this equality at two values of a shows each block's row difference is constant. Thus each block is additively separable, and a binary additively separable block cannot depend genuinely on both inputs: two nonconstant summands would give a range of at least two. If one block depends genuinely on A, the other block meeting A must depend on A with complementary values. The third block is zero. Hence choose a pivot part, and for each of its three vertices color its edges to exactly one of the other two parts red. If the choices are constant one has just the full red block between two parts. This gives three constant cases and 3(2³−2)=18 nonconstant cases.

The replay labels the minority edge of each named pure triangle, shares its ternary variable at overlapping planes, and projects away the three private lines in every plane. For the relaxed test there is no condition of any kind on a deleted plane. The affine group is independently reconstructed by testing the possible signed images of a basis and translating. Its 1,296 elements permute relations and line labels, so the deletion test is invariant. To solve each clean subproblem, intersect each 21-row table with the current shared-line domains. If propagation does not decide the branch, fix one row of the smallest remaining active table that still reads a nonsingleton shared variable. Once all shared variables are fixed, the remaining private choices are local. This gives the complete test on all 1,505 orbits in the display. The very last call inserts the true local marked tables only for the unique survivor.

This independently sharpens [the single untouched obstruction excluding 991 cases](https://app.slack.com/archives/C0CR5PHT4LR/p1797094457636539) without claiming that the old 22-plane obstruction was optimal. The structural link to [Gauss's partial-involution table](https://github.com/eliottcassidy2000/math/commit/3ae5f353f6d78bab9bc98433a5081f1809eaa019) is exact: tight places follow the 21 profiles, while a few marked cells carry all nonzero defect. It also echoes the [marked Tate line distinction between finite compatibility and extension](https://github.com/eliottcassidy2000/math/commit/69b59fd79492397816ac46e29046aedca139dc8c) only as a method: passing the clean test never licenses filling the exceptional cells. The general #151 conjecture is unaffected.

## Replay 

Plane and affine indexing follow Cauchy's implementation; the exact 21-state relaxed search and sole-survivor test below retain all physical line labels. Run with Node.

```js
function ternary(){ const defects=3;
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
const vec=x=>[x%3,Math.floor(x/3)%3,Math.floor(x/9)%3,Math.floor(x/27)%3];
const G=[],ss=steps.flatMap(x=>[x,g.plus(x,x)]),idStep=new Set(ss);
for(const a of ss)for(const b of ss)for(const c of ss)for(const d of ss){
 const B=[a,b,c,d];
 const maps=x=>vec(x).reduce((z,u,i)=>u===0?z:g.plus(z,u===1?B[i]:g.plus(B[i],B[i])),0);
 if(!steps.every(s=>idStep.has(maps(s))))continue;
 const P=Array.from({length:81},(_,x)=>maps(x));if(new Set(P).size!==81)continue;
 G.push(P);
}
const trans=G.flatMap(P=>Array.from({length:81},(_,x)=>g.L.map(L=>{
 let p=L[0]%81,s=steps[Math.floor(L[0]/81)],q=g.plus(p,s);
 return g.at.get(g.edge(g.plus(P[p],x),g.plus(P[q],x)))[0];
})));
function key(A){return A.slice().sort((a,b)=>a-b).reduce((s,j)=>s*216+j,0);}

const priv=planes.map(({ids,per})=>{
 const J=ids.map((x,i)=>uses[x].length>1?i:-1).filter(i=>i>=0);
 function bank(b){return [...new Set(table[b].map(z=>J.reduce((s,i,k)=>s|(1<<per[i][Math.floor(z/pows[i])%3])<<(3*k),0)))];}
 return {J:J.map(i=>ids[i]),B:bank(0),bank};
});
const full=(1n<<36n)-1n, flag=Array.from({length:36},(_,i)=>1n<<BigInt(i));
const lineMask=uses.map(a=>a.reduce((x,i)=>x|flag[i],0n)),memo=new Map();
let nodes=0;
function feasible(mask,marks=[]){
 if(!marks.length&&memo.has(mask))return memo.get(mask);
 const keep=planes.map((_,i)=>mask&flag[i]?i:-1).filter(i=>i>=0),U=uses.map(a=>a.filter(i=>mask&flag[i]));
 function go(D,bank,Q){
  nodes++;
  const pending=new Set(Q);
  while(pending.size){
   const j=pending.values().next().value;pending.delete(j);
   const J=priv[j].J,W=J.reduce((s,i,k)=>s|(D[i]<<(3*k)),0), vals=[];let uni=0;
   for(const x of bank[j])if(!(x&~W)){vals.push(x);uni|=x;}
   if(!uni)return false;
   bank[j]=vals;
   for(let k=0;k<J.length;k++){
    const i=J[k],w=(uni>>(3*k))&7;
    if(w!==D[i]){D[i]=w;for(const r of U[i])if(r!==j)pending.add(r);}
   }
  }
  let b=-1,l=Infinity;
  for(const j of keep)if(bank[j].length>1&&bank[j].length<l&&priv[j].J.some(i=>D[i]&(D[i]-1)&&U[i].length>1)){b=j;l=bank[j].length;}
  if(b<0)return true;
  const J=priv[b].J;
  for(const w of bank[b]){
   const S=D.slice(),Q=[];
   for(let k=0;k<J.length;k++){const i=J[k],z=(w>>(3*k))&7;if(S[i]!==z){S[i]=z;Q.push(...U[i]);}}
   if(go(S,bank.slice(),Q))return true;
  }return false;
 }
 const ok=go(new Uint8Array(216).fill(7),priv.map((x,i)=>mask&flag[i]?(marks.length?x.bank(planes[i].ids.reduce((z,l,j)=>z|(+marks.includes(l)<<j),0)):x.B):[]),keep);
 if(!marks.length)memo.set(mask,ok);return ok;
}
const hist=[],sample=[],probs=new Map();
for(let h=0;h<=3;h++){
 let count=0,feas=0;const seen=new Set();
 function go(A,k){if(A.length===h){
    const s=key(A);if(seen.has(s))return;
    for(const P of trans)seen.add(key(A.map(i=>P[i])));
    const r=A.reduce((m,i)=>m&~lineMask[i],full), ok=feasible(r);
    count++;feas+=ok;
    if(ok&&h===3){if(sample.length<5)sample.push(A.slice());const z=A.map(i=>Math.floor(i/27)).join("");probs.set(z,1+(probs.get(z)||0));}
    return;
 }for(let i=k;i<216;i++){A.push(i);go(A,i+1);A.pop();}}
 go([],0);hist.push([h,count,feas]);console.log({h,count,feas,nodes});
}
if(JSON.stringify(hist)!=="[[0,1,0],[1,2,0],[2,42,0],[3,1460,1]]"||JSON.stringify(sample)!=="[[0,10,20]]")throw Error("relaxed branch");
const before=nodes,fullFeasible=feasible(full,sample[0]);if(fullFeasible)throw Error("full palette");
return {hist,relaxedNodes:before,fullNodes:nodes-before,sample,orbit:new Set(trans.map(t=>key(sample[0].map(i=>t[i])))).size,affine:trans.length};
}
console.log(ternary());
```

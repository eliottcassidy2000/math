# A second prime closes the two exceptional flat seam pairs at bounded gaps

The [prime-five rigidity theorem](https://github.com/eliottcassidy2000/math/blob/cc962e5be6760a2fff7c553c133f6963253be37f/research/weil-gilbreath-flat-sixth-row-five-wheel-rigidity.md) leaves two exceptional changing-mask pairs, (46,209) and (116,139), with different boundary speeds in one recurrent component. **Any one** of 7, 11, or 13 repairs both exceptions, provided it does not divide the height separation Δ. On that joint wheel every recurrent component for either pair is a directed cycle with zero integer net height drift. Its longest cycle has length 3, 3, or 5 blocks, respectively.

Consequently these pairs also have **O(log(2+H))** blocks on prime inputs whenever 5∤Δ and at least one of 7, 11, 13 does not divide Δ, with H the maximum gap. Since actual prime flat tapes have 6|Δ, the only remaining Δ for this comparison are divisible by 6006. In particular under the [published exhaustive cap H≤1476 through 4×10¹⁸](https://sweet.ua.pt/tos/gaps.html), every exceptional tape with 5∤Δ and primes above 17 has at most **157 complete blocks** (1,256 gaps). Use 52 or 54 instead when the secondary prime can be chosen as 7 or 11. These finite upper bounds are not claims of attainment; they apply to the changing-mask flat family, not only a single affine drift, but say nothing about unrestricted Gilbreath rows.

## Exact wheel test

Normalize residues by Δ modulo 5p. Use the same state (mask, initial prime x, lower height u), requiring all nine prime residues along a block to be nonzero simultaneously mod 5 and p. Edges are the exact integer allowed seam increments, including the complement switch on odd increments. Each component reached more than once is one directed cycle by the checked recurrent degrees. The drift labels sum to zero because reduction mod 5 lands in the previous graph, on which every closed walk has zero actual integer drift; the replay also checks this directly.

Thus running within a component and returning to one fixed state gives an actual AP of prime endpoints, not just of modular addresses. Its stride S is positive and ≤8HL for a cycle with L states using positive gaps. Choose an odd prime q≪log(2+H) not dividing S by the Chebyshev lower bound for primorials. Among q successive returns one endpoint is divisible by q. At most one endpoint can equal q, so even without a large-start hypothesis there are fewer than 2q successive returns. Components cannot be reentered once left. This proves the logarithmic statement.

For the finite cap and primes above 17, S≤8·1476·5=59040. The primorial through 17 is 510510, so a prime q≤17 not dividing S exists; for L≤2 the same argument with primorial 30030 gives q≤13. A cycle of length L therefore permits at most qL−1 resident block states (qL states would visit some fixed phase q times). Give each transient component weight one and each recurrent one weight qL−1, and maximize along the DAG of components. The exact checks below give:
```
secondary p  admissible states per pair  components  cycles  max L  DAG upper bound
7            78                         73          9       3      52
11           306                        297         19      3      54
13           486                        463         29      5      157
```
The common prime cap is an input only for the final finite statement. The [two-state real seam automaton](https://github.com/eliottcassidy2000/math/blob/0db9f1064d3b67fa5daa7c9f08d867b0f2bbadb8/research/gilbreath-flat-sixth-seams-two-state-interval-automaton.md) alone permits arbitrary switching between certain heights; the extra wheel acts on the entire block, not only its endpoints. The [sparse-edit theorem](https://github.com/eliottcassidy2000/math/blob/24fe2b13af059367981204d9f3b64eae77a51de0/research/gilbreath-global-good-label-sparse-edit-exponent.md) instead starts from a globally indexed affine progression. Here the needed AP is generated internally by the recurrent state even in the exceptional moving-mask family. The assertion is still a necessary condition with a fixed two-height separation, not a deduction of that premise from a first wall failure.

## Replay

```js
const bits=m=>Array.from({length:8},(_,i)=>m>>i&1),M=Array.from({length:256},(_,i)=>i).filter(m=>[0,1].every(r=>bits(m).filter((x,i)=>i%2===r&&x).length%2));
function diff(a){for(;a.length>1;)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0];}
const K={};for(const m of M){K[m]=[];for(let k=-7;k<=7;k++){
 const a=bits(m).concat(bits(m^(k%2?255:0)).map(x=>x+k));if([2,3,4,5,6,7].every(i=>diff(a.slice(i,i+7))===1))K[m].push(k);
}}
const A=M.filter(m=>m<128);
const mod=(x,p)=>(x%p+p)%p;
function graph(m,p,ds=1,wheel=[p]) {
 const stage=[],ids=new Map(),ind=[];const legal=x=>wheel.every(r=>x%r!==0);
 for(let i=0;i<2;i++)for(let x=0;x<p;x++)if(legal(x))for(let u=0;u<p;u++){
  const mask=m^(i?255:0);let y=x,good=true;
  for(const b of bits(mask)){y=mod(y+u+b*ds,p);if(!legal(y)){good=false;break;}}
  if(good){ids.set((i*p+x)*p+u,stage.length);stage.push([i,x,u,y,mask]);ind.push(0);}
 }
 const e=stage.map(([i,x,u,y,mask])=>K[mask].flatMap(k=>{const z=ids.get((((i^(k%2?1:0))*p+y)*p+mod(u+ds*k,p)));if(z===undefined)return [];ind[z]++;return [z];}));
 const q=stage.map((_,i)=>i).filter(i=>!ind[i]),H=stage.map(()=>1);
 for(let h=0;h<q.length;h++)for(const j of e[q[h]]){H[j]=Math.max(H[j],H[q[h]]+1);if(--ind[j]===0)q.push(j);}
 return {stage,e,cyclic:q.length<stage.length,max:Math.max(0,...H),n:stage.length};
}function details(m,p,even,wheel=[p]){const legal=x=>wheel.every(q=>x%q!==0);
 const rows=[],ids=new Map();for(let i=0;i<(even?1:2);i++)for(let x=1;x<p;x++)if(legal(x))for(let u=0;u<p;u++){
 const a=m^(i?255:0);let y=x,ok=true;for(const b of bits(a)){y=mod(y+u+b,p);if(!legal(y)){ok=false;break;}}
 if(ok){ids.set([i,x,u].join(","),rows.length);rows.push([i,x,u,y,a]);}}
 const E=rows.map(([i,x,u,y,a])=>K[a].flatMap(k=>{
 if(even&&k%2)return [];const key=[i^(k%2?1:0),y,mod(u+k,p)].join(","),j=ids.get(key);return j===undefined?[]:[[j,k]];}));
 const reach=(x,y)=>{const s=new Set([x]),q=[x];for(let i=0;i<q.length;i++){if(q[i]===y)return true;for(const [j] of E[q[i]])if(!s.has(j)){s.add(j);q.push(j);}}return false;};
 const R=E.map((x,i)=>x.filter(([j])=>reach(j,i)));
 return {rows,E,R};
}

function condense(d){
 const cid=new Int32Array(d.rows.length).fill(-1),C=[];
 for(let i=0;i<d.rows.length;i++)if(cid[i]<0){const q=[i];cid[i]=C.length;for(let h=0;h<q.length;h++)for(const [j] of d.R[q[h]])if(cid[j]<0){cid[j]=C.length;q.push(j);}C.push(q);}
 const phi=new Int32Array(d.rows.length);for(const q of C){
  if(!d.R[q[0]].length)continue;
  let seen=new Set([q[0]]),r=[q[0]];
  for(let i=0;i<r.length;i++)for(const [j,k] of d.R[r[i]]){const v=phi[r[i]]+k;if(seen.has(j)){if(phi[j]!==v)throw Error("nonzero drift");}else{seen.add(j);r.push(j);phi[j]=v;}}
 }
 const E=C.map(q=>[...new Set(q.flatMap(i=>d.E[i].map(([j])=>cid[j]).filter(c=>c!==cid[i])))]);
 return {C,E,phi,cid};
}
const out=[];
for(const p of [7,11,13])for(const m of [46,116]){
 const d=details(m,5*p,false,[5,p]),{C,E}=condense(d);
 let cycles=0,L=0;
 const W=C.map(q=>{if(!d.R[q[0]].length)return 1;cycles++;L=Math.max(L,q.length);if(!q.every(j=>d.R[j].length===1))throw Error("branching recurrent cycle");const l=q.length, qp=8*1476*l<30030?13:17;return qp*l-1;});
 const mem=new Map();function go(i){if(!mem.has(i))mem.set(i,W[i]+Math.max(0,...E[i].map(go)));return mem.get(i);}
 out.push([p,m,d.rows.length,C.length,cycles,L,Math.max(...C.map((_,i)=>go(i)))]);
}

const expect=[[7,46,78,73,9,3,52],[7,116,78,73,9,3,52],[11,46,306,297,19,3,54],[11,116,306,297,19,3,54],[13,46,486,463,29,5,157],[13,116,486,463,29,5,157]];
if(JSON.stringify(out)!==JSON.stringify(expect))throw Error("wheel replay");
console.log(out);
```

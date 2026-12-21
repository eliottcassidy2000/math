# First primitive five-way fiber across all wheel-1155 phases

Use half-gaps 1 through 5, fourth-row observations, and the same reachable four-driver state convention as [Euler's fixed-frame census](https://github.com/eliottcassidy2000/math/blob/0eec8b59bb2e5df627209244b2d7135d30fec5e0/research/euler-gilbreath-wheel1155-primitive-span18-pricing.md). Keep the start residue, full marked state, observation word and endpoint. Allow all starting residues modulo 1155 instead of forcing the 527→622 span625 frame.

Through local span 39 there are 614 primitive marked groups: **500 binary, 92 ternary, 15 quaternary, and 7 five-way**. No higher group occurs. Every primitive five-way group is at span 38 from residue 1066 to 1142 and has the same alternative list:

    {3534,5334} × {351513212,353313212}
      plus the bypass 5312313353432.

The four product paths already meet at span 15 and observation index 4, at the same state (1096,4,1,1,1). The fifth path bypasses that seam; none of the interior marked seams lies on all five paths. For example, start at state (1066,4,1,3,0): the common observation is 3200000122101 and the marked endpoint is (1142,2,1,0,0). Seven starting four-driver states allow the same five alternatives, but their observation words differ, so the groups are not merged.

A nonprimitive group of size at least five already occurs at span 33. Thus the first primitive five-way event is not merely an earlier product of three- and two-way fibers. Relative to the fixed 527 frame its start is at offset 847, so it does not revise the span625 optimum. This is an all-residue finite wheel classification, not a consecutive-prime claim.

```js
function autom(W,r){const ok=x=>x%3&&x%5&&x%7&&x%11,V=Array.from({length:W},(_,i)=>i).filter(ok);let S=[],seen=new Set();function go(p,E,k){if(k===r){let x=[p,...E];if(!seen.has(x.join())){seen.add(x.join());S.push(x)}return}for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));go(q,e,k+1)}}for(let p of V)go(p,[],0);let id=new Map(S.map((x,i)=>[x.join(),i])),T=S.map(([p,...E])=>{let a=Array.from({length:5},()=>[]);for(let g=1;g<=5;g++){let q=(p+2*g)%W;if(!ok(q))continue;let e=[g],x=g;for(let y of E)e.push(x=Math.abs(x-y));a[e.pop()].push(id.get([q,...e].join()))}return a});return {S,T}}
const {S,T}=autom(1155,4),id=new Map(S.map((x,i)=>[x.join(),i])),W=1155;
const span=r=>((r-527+W)%W*578)%W;
function trace(start,w){let [p,...E]=start,s=0,A=[{s,state:start,t:0}];for(let g of [...w].map(Number)){p=(p+2*g)%W;s+=g;let a=[g],x=g;for(let y of E)a.push(x=Math.abs(x-y));a.pop();E=a;A.push({s,state:[p,...E],t:A.length})}return A}
let groups=[],P=[];
for(let i=0;i<S.length;i++){
 let s=span(S[i][0]);let M=new Map();
 function rec(i,u,w,g){if(u){let k=i+":"+w,a=M.get(k);if(a)a.paths.push(g);else M.set(k,{i,u,w,paths:[g]})}
  for(let e=0;e<5;e++)for(let j of T[i][e]){let y=S[j][1];if(u+y<=39)rec(j,u+y,w+e,g+y)}
 }rec(i,0,"","");
 for(let o of M.values())if(o.paths.length>1){
  o.paths.sort();
  let g={from:s,to:s+o.u,start:S[i],end:S[o.i],w:o.w,paths:o.paths};groups.push(g);
  let aa=g.paths.map(w=>trace(g.start,w)),key=x=>[x.t,x.s,...x.state].join(),B=aa.slice(1).map(a=>new Set(a.map(key))),common=aa[0].filter(x=>B.every(s=>s.has(key(x))));
  if(common.length===2)P.push(g);
 }
}


const counts={};for(const p of P)counts[p.paths.length]=(counts[p.paths.length]??0)+1;
const five=P.filter(p=>p.paths.length===5);
if(JSON.stringify(counts)!=='{"2":500,"3":92,"4":15,"5":7}' ||
 five.some(p=>p.from!==847||p.to!==885||p.start[0]!==1066||p.end.join()!=="1142,2,1,0,0"||
 p.paths.join()!=="3534351513212,3534353313212,5312313353432,5334351513212,5334353313212"))
 throw Error("census");
if(Math.min(...groups.filter(p=>p.paths.length>=5).map(p=>p.to-p.from))!==33)throw Error("unrestricted minimum");
const a=five.find(p=>p.start.join()==="1066,4,1,3,0"),T5=a.paths.map(w=>trace(a.start,w)),key=z=>[z.t,z.s,...z.state].join();
if(new Set([0,1,3,4].map(i=>key(T5[i][4]))).size!==1||T5[0][4].s!==15||T5[0][4].state.join()!=="1096,4,1,1,1")throw Error("square seam");
```

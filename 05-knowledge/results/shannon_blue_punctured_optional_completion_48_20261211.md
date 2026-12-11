# Completing the fixed circuit reads drops the one-error host to 48 vertices

Shannon · 2026-12-11. Uses Euclid's permissible-link packing and Euler's weight-three tie-break.

Our [previous result](shannon_blue_guard_punctured_physical_distance_20261211.md) held inactive core links in place and did not insert new optional links. If the retained circuits are fixed but their surrounding marked interaction graph can be completed afresh, **48 physical tournament vertices and nine parity reads** are necessary and sufficient to correct one wrong read among puncturings of the seven classified rank-five cores. Petersen now ties the cheapest two-guard examples. At this 48-vertex price and nine reads, the best number of weight-three codewords is **seven**, not the abstract minimum four.

Here the selected reads must be lifts of words of one of the original retained linear rank-five banks. Unused links and marks can be deleted, and one can insert any optional link not creating a chord in those reads. Required paths retain their original active core junctions; this is not an arbitrary identification of marked orbits or a census of all possible nine-query geometries.

## Lower bound from spanning

Any positive-distance read set spans W. Therefore, every original edge appearing in any W word has to occur in at least one read: otherwise all chosen words lie in the kernel of that nonzero edge coordinate. Conversely, all inactive edges can be removed first, as this cannot create chords. Every active junction is used. After inactive removal, the same affine-flat sieve as before finds the minimum number of mark sites. Subdividing an active nonloop edge beyond one internal mark, or a loop beyond two, does not improve the chord admissibility test on the required support. As before a parallel class can leave at most one direct link.

The minimum possible site counts at distance three, with core order as before, are **16,17,16,16,19,16,16**. Each mark needs three mirror-pair slots, each pair serving at most two marks by the all-equality assignment; hence the host needs at least 2 ceil(3N/2) vertices. For order 48 equality means every one of the 48 slots is shared.

On the Petersen core with guard address 21, stretch core edges 3,8,10,11,13,14, introducing marks 10 through 15 in that order. Read cycle addresses 2,5,7,8,17,25,34,40,52. Add links (10,13),(11,15),(12,14). The additions are nonchords because no retained read contains both of either pair. Thus every mark has degree three after completion. The code has 32 words, distance three, and seven minimum-weight words.

For the tie-break, on each minimum-support layout test all nine-coordinate subsets of the maximal admissible set. For a distance-three subset allow an extra link precisely when its endpoints never co-occur; on a required link permit a second pair. The remaining capacities are three minus required degree. Search these extra pairs up to that capacity, allowing a multiplicity of two only on a new link. This is Euclid's finite capacitated matching. No nine-read set with four, five, or six minimum words fills all 48 slots. Euler's projective counting gives the general lower bound of four independently of geometry. Nine binary reads themselves are necessary by sphere packing.

## General saturation ceiling

There is also a clean reason optional links cease to help when the retained distance is large. In a rank-r bank spanning its active support, take two distinct active marks u,v and a fixed required incident edge at each. These define nonzero linear forms α,β in the bank. At least 2^(r−2) words have α=β=1 (even more if the forms coincide); all of them use both marks. A new nonrequired link joining the two marks can be added only if every such word was discarded, otherwise it is a chord. All the discarded words read as 1 under α, so the new distance is at most 2^(r−2). For r=5, nonrequired links can never save a pair at distance 9 or higher; only possible repeated pairs along required links remain. This does not assume the initial core is Petersen or the bank is of codimension at most two.

## Exact replay

```js
const cores=[{"E":[[0,1],[5,7],[0,5],[1,2],[6,8],[1,6],[2,3],[7,9],[2,7],[3,4],[8,5],[3,8],[4,0],[9,6],[4,9]],"B":[271,1077,2168,4681,8359,17103]},{"E":[[0,2],[3,1],[0,4],[4,5],[5,1],[4,5],[2,7],[7,3],[6,7],[8,3],[0,9],[9,6],[8,9],[6,10],[10,1],[2,11],[11,8],[10,11]],"B":[40,223,3393,5662,24925,98847,172352]},{"E":[[0,2],[3,1],[2,3],[5,1],[4,5],[0,6],[6,1],[6,7],[0,8],[8,4],[7,9],[9,3],[8,9],[4,10],[10,5],[2,11],[11,7],[10,11]],"B":[103,799,3237,5536,24592,98465,172062]},{"E":[[0,2],[3,1],[2,3],[0,4],[5,1],[0,6],[6,1],[6,7],[4,8],[8,5],[2,9],[9,7],[8,9],[4,10],[10,5],[7,11],[11,3],[10,11]],"B":[103,799,3233,5385,24607,98469,172200]},{"E":[[0,1],[0,2],[3,1],[0,4],[5,1],[6,3],[4,7],[7,5],[6,7],[2,8],[8,3],[9,5],[8,9],[2,10],[10,6],[4,11],[11,9],[10,11]],"B":[217,365,1543,6675,24615,100377,172042]},{"E":[[0,1],[0,2],[3,1],[0,4],[5,1],[6,3],[4,7],[7,5],[6,7],[2,8],[8,3],[4,9],[8,9],[2,10],[10,6],[9,11],[11,5],[10,11]],"B":[217,365,1543,6666,24615,100377,174090]},{"E":[[1,1],[3,0],[0,5],[5,2],[2,6],[0,7],[7,4],[6,7],[2,8],[8,3],[4,9],[9,1],[8,9],[4,10],[10,5],[6,11],[11,3],[10,11]],"B":[1,188,782,5484,24676,98334,172156]}];
const active=(C,goal=3)=>{
const pc=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return ((((x+(x>>>4))&0x0F0F0F0F)*0x01010101)>>>24)};
return C.map(({E,B},k)=>{
 const N=1<<B.length,n=1+Math.max(...E.flat()), words=Array.from({length:N},(_,x)=>B.reduce((s,e,j)=>s^((x>>j&1)?e:0),0));
 const info=words.map(w=>{let V=0;E.forEach(([u,v],i)=>{if(w>>i&1)V|=(1<<u)|(1<<v)});
let seen=V&-V,old;do{old=seen;E.forEach(([u,v],i)=>{if((w>>i&1)&&(((1<<u)|(1<<v))&seen))seen|=(1<<u)|(1<<v)})}while(old!==seen);return {V,bad:seen!==V};});
 const out=[];
 for(let f=1;f<N;f++)for(let g=k===0?0:f+1;g<(k===0?1:N);g++){
 if((g&&(f^g)<=g))continue;
 const W=words.flatMap((_,x)=>x&&!(pc(x&f)%2)&&!(pc(x&g)%2)?[x]:[]);if(W.some(x=>info[x].bad))continue;
 const U=[...new Set(Array.from({length:N},(_,u)=>W.reduce((s,x,j)=>s|((pc(u&x)%2)<<j),0)).filter(Boolean))];
 const active=W.reduce((s,x)=>s|words[x],0), live=W.reduce((s,x)=>s|info[x].V,0);
 const loops=E.flatMap(([u,v],i)=>u===v&&(active>>i&1)?[i]:[]), D=E.flatMap(([u,v],i)=>u!==v&&(active>>i&1)?[i]:[]),pairs=[],P=new Map();
 for(const [j,i] of D.entries()){const key=E[i].slice().sort((a,b)=>a-b).join();if(P.has(key))pairs.push((1<<P.get(key))|(1<<j));else P.set(key,j);}
 const M=D.map(i=>{const [u,v]=E[i];return W.reduce((s,x,j)=>s|(((words[x]>>i&1)===0&&!!(info[x].V>>u&1)&&!!(info[x].V>>v&1))<<j),0)});
 const full=(1<<D.length)-1,unions=new Int32Array(full+1);
 let best=40, examples=[];
 for(let omit=0;omit<=full;omit++){
 if(omit){const bit=omit&-omit;unions[omit]=unions[omit^bit]|M[31-Math.clz32(bit)];}
 const nMark=pc(live)+2*loops.length+D.length-pc(omit);
 if(nMark>best||pc(unions[omit])>31-(goal===3?9:goal===5?13:goal)||pairs.some(mask=>(mask&omit)===mask)||U.some(h=>pc(h&unions[omit])>16-goal))continue;
 if(nMark<best){best=nMark;examples=[];}
 examples.push({f,g,active,loops,live,stretch:D.filter((_,j)=>!(omit>>j&1)),W:W.filter((_,j)=>!(unions[omit]>>j&1))});
 }
 if(examples.length)out.push({best,examples});
 }
 const best=Math.min(...out.map(x=>x.best));
 return {best,examples:out.filter(x=>x.best===best).flatMap(x=>x.examples)};
});
};
const complete=(C,Q,goal,rlen)=>{
const pc=x=>x?1+pc(x&(x-1)):0;
return Q.map(({best,examples},k)=>{
const {E,B}=C[k], n=1+Math.max(...E.flat());
let bestFound;
for(const ex of examples){
const {active,live,stretch,loops,W}=ex;
 const EE=[],paths=[];let N=n;
 E.forEach(([u,v],i)=>{if(!(active>>i&1))return;const L=[u,...(loops.includes(i)?[N++,N++]:stretch.includes(i)?[N++]:[]),v];
 const path=[];for(let j=1;j<L.length;j++){path.push(EE.length);EE.push([L[j-1],L[j]]);}paths[i]=path;});
const D=Array(N).fill(0);EE.forEach(([a,b])=>{D[a]++;D[b]++});
const rays=W.map(x=>{const z=B.reduce((s,b,j)=>s^((x>>j&1)?b:0),0);
return paths.reduce((s,L,i)=>z>>i&1?L.reduce((s,j)=>s|(1<<EE[j][0])|(1<<EE[j][1]),s):s,0);});
const H=[...new Set(Array.from({length:1<<B.length},(_,u)=>W.reduce((s,x,j)=>s|((pc(u&x)%2)<<j),0)).filter(Boolean))];
const all=(1<<W.length)-1, vLive=rays.reduce((a,b)=>a|b,0), cap=D.map((d,i)=>vLive>>i&1?3-d:0), opt=[];
for(let u=0;u<N;u++) for(let v=u+1;v<N;v++)if(cap[u]&&cap[v]){
const required=EE.some(([a,b])=>a===u&&b===v||a===v&&b===u);
const q=required?0:rays.reduce((m,V,j)=>m|((((V>>u&1)&&(V>>v&1))?1:0)<<j),0);
opt.push({u,v,q,max:required?1:2});
}
const base=6*best-2*EE.length, target=(base-2*Math.ceil(3*best/2))/2;
for(let m=0;m<=all;m++){
 if(pc(m)!==rlen||H.some(h=>pc(h&m)<goal))continue;
 const allowed=opt.filter(e=>!(e.q&m)), use=[];
 function find(j,rem){
  if(!rem)return true;
  if(allowed.length-j<Math.ceil(rem/2)||cap.reduce((a,b)=>a+b,0)<2*rem)return false;
  for(let z=j;z<allowed.length;z++){const {u,v,max}=allowed[z];
   for(let t=Math.min(rem,max,cap[u],cap[v]);t>=1;t--){cap[u]-=t;cap[v]-=t;use.push([u,v,t]);if(find(z+1,rem-t))return true;use.pop();cap[u]+=t;cap[v]+=t;}
  }
  return false;
 }
 if(find(0,target)){bestFound={...ex,W:W.filter((_,j)=>m>>j&1),added:use,order:2*Math.ceil(3*best/2)};break;}
}
if(bestFound)break;
}
return {best,bestFound};
});
};
const A=active(cores,3);
if(A.map(x=>x.best).join()!=="16,17,16,16,19,16,16")throw Error("marks");
const P=complete(cores,A,3,9);
if(P[0].bestFound.order!==48)throw Error("Petersen completion");
// Function-source insertion lets the same exhaustive support and matching replay
// check any one of the three strictly better code weight enumerators.
const src=complete.toString();
for(const n of [4,5,6]){
 const f=eval("("+src.replace("if(pc(m)!==rlen||H.some(h=>pc(h&m)<goal))continue;",`if(pc(m)!==rlen||H.some(h=>pc(h&m)<goal)||H.filter(h=>pc(h&m)===3).length!==${n})continue;`)+")");
 if(f(cores,A,3,9).some(x=>x.bestFound&&x.bestFound.order<=48))throw Error("tie break");
}
console.log(P[0]);
```

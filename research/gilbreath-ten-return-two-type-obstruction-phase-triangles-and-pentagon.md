# A five-prime proof of the ten-return three-type threshold: triangles and a pentagon

The [minimum alphabet census](https://github.com/eliottcassidy2000/math/blob/44ff5d50d66f78de902eac745f1b1774a14c53e6/research/heraclitus-gilbreath-hub-minimum-alphabet-and-period.md) gives three types at depth ten. The lower bound already follows from the five-prime bank **293, 389, 337, 419, 331**. The bank is inclusion-minimal for this task (no claim of minimum cardinality among all banks).

At any fixed start phase for each prime, intersect its allowed digit sets at each of the 50 physical coordinates. Form a conflict graph on the ten returns: connect returns i and j if some named digit has disjoint allowed sets. Positions using a common return type must be an independent set. Thus an odd cycle prevents using only two types. This projection is stronger than comparing aggregate guard histograms and does not require enumerating two-type tapes.

The five primes have respectively 2, 2, 1, 1 and 3 legal phases, just twelve phase combinations. Eight have an empty digit domain, so admit no tape at all. The four viable combinations have the following certificates; return positions are one-based.

| phases in bank order | odd cycle of return positions |
| -- | -- |
| 199,151,105,382,108 | 4–5–7–4 |
| 199,151,105,382,111 | **1–4–2–7–6–1** |
| 199,195,105,382,108 | 4–5–6–4 |
| 199,195,105,382,111 | 4–5–6–4 |

The second chart really needs five marked returns: every four positions can be filled by at most two return types while respecting the same phase-box restrictions on those positions. The replay checks all 210 four-sets with the actual digit intersections, not merely graph bipartiteness. This is an exact 3→5 change of *witness size* (triangle versus pentagon), not a claim that the entire conflict graph is a degree-two Moore graph.

For general fixed phase boxes, graph coloring is necessary but can lose information: three allowed digit sets {0,1}, {0,2}, {1,2} have pairwise intersections and no common digit. A lossless version places a hyperedge on each minimally incompatible collection of return slots. Its rank is at most three: a failed coordinate has at most three digits, and one slot excluding each digit suffices. Then a coloring by k return types exists iff the hypergraph can be colored with k colors, since for each color the coordinate intersections can be filled independently. Here the graph suffices to prove the lower bound in every viable chart.

Each prime in the displayed bank has a physical two-type omission witness passing the other four; the replay checks the raw offsets. These witnesses establish inclusion-minimality only. The known three-type witness for the full bank supplies sharpness. This concerns wheel phases, not actual consecutive primes.

## Replay

Start from `blocks` in the [named five-block compiler](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md).
```js

const primes=[293,389,337,419,331],V=blocks.filter(b=>b.length>1);
const F=V.map(v=>(1<<v.length)-1);
function phaseBoxes(p){
 const A=Array.from({length:p},(_,r)=>{
  const D=blocks.map(b=>b.reduce((s,a,k)=>a.every(o=>(r+o)%p)?s|(1<<k):s,0));
  return D.every(Boolean)?D.filter((_,i)=>blocks[i].length>1):null;
 });
 return A.flatMap((_,r)=>{
  const B=Array.from({length:10},(_,j)=>A[(r+60060*j)%p]);
  return B.every(Boolean)?[[r,B.flat()]]:[];
 });
}
const C=primes.map(phaseBoxes);
if(JSON.stringify(C.map(B=>B.map(x=>x[0])))!=="[[199,204],[151,195],[105],[382],[108,111,290]]")throw Error("wrong phases");
const Cases=[[[199,151,105,382,108],[3,4,6]],[[199,151,105,382,111],[0,1,3,5,6]],[[199,151,105,382,290],29],[[199,195,105,382,108],[3,4,5]],[[199,195,105,382,111],[3,4,5]],[[199,195,105,382,290],20],[[204,151,105,382,108],23],[[204,151,105,382,111],22],[[204,151,105,382,290],23],[[204,195,105,382,108],34],[[204,195,105,382,111],22],[[204,195,105,382,290],20]];
let seen=0;
function audit(r,M,t){
 if(t<5){ C[t].forEach(([s,N])=>audit([...r,s],M.map((x,i)=>x&N[i]),t+1));return; }
 seen++;
 const [,w]=Cases.find(([s])=>s.join()===r.join()); 
 if(typeof w==="number"){if(M[w])throw Error("nonempty digit");return;}
 const disjoint=(i,j)=>F.some((_,k)=>!(M[5*i+k]&M[5*j+k]));
 const cycle=w.length===3?w:[0,3,1,6,5];
 if(!cycle.every((i,j)=>disjoint(i,cycle[(j+1)%cycle.length])))throw Error("not an odd cycle");
 if(w.length===5){
  const A=Array.from({length:10},(_,i)=>i);
  const compatible=U=>F.every((x,k)=>U.reduce((a,i)=>a&M[5*i+k],x));
  for(let a=0;a<10;a++)for(let b=a+1;b<10;b++)for(let c=b+1;c<10;c++)for(let d=c+1;d<10;d++){
   const J=[a,b,c,d]; let yes=false;
   for(let m=0;m<8;m++){const U=[a],Z=[];for(let j=1;j<4;j++)(m>>(j-1)&1?U:Z).push(J[j]);yes||=compatible(U)&&compatible(Z);}
   if(!yes)throw Error("a four-slot obstruction exists");
  }
 }
}
audit([],Array.from({length:50},(_,j)=>F[j%5]),0);
if(seen!==12)throw Error("bad census");
const offsets=id=>{
 const a=[36,12,6,3,1].map((m,i)=>Math.floor(id/m)%V[i].length);
 let i=0;return blocks.flatMap(b=>b[b.length>1?a[i++]:0]);
};
const witnesses=[[0,0,0,29,0,29,29,0,0,0],[36,36,36,32,36,36,32,32,32,32],[17,17,17,102,17,102,17,17,17,17],[3,3,3,102,3,102,102,3,3,3],[17,78,17,78,17,78,17,17,17,17]];
for(let i=0;i<5;i++){
 const w=witnesses[i];for(let j=0;j<5;j++){
  const p=primes[j],hit=new Set(w.flatMap((id,k)=>offsets(id).map(o=>(o+60060*k)%p)));
  if((hit.size===p)!==(i===j))throw Error("bad omission witness");
 }
}

```

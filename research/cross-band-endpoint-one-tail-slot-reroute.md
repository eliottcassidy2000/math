# A one-slot reroute for optimal mixed endpoint detection

The n+1 report budget was just established by [adaptive cycle rerouting](https://github.com/eliottcassidy2000/math/blob/96f9da776cb0e4fc4211e4048dde2c3422b85d0f/research/adaptive-cycle-reroute-mixed-endpoint-budget.md) and by [adaptive theta completion](https://github.com/eliottcassidy2000/math/blob/e3bbe5fd68cbc4358a0168e5b32f2c439de933e3/research/cross-band-endpoint-adaptive-theta-completion-all-mixed-sizes.md). The adaptation is local: for mixed sizes with largest order n≥6, at most **one pre-final component** need change, in one of three predesignated tail slots on one largest board. No smaller opening changes, nor does any other largest board reroute. The 6→7 test needs one such change in the worst case. The promises are at most one active nonzero cut, at most one wrong pooled report, one endpoint comparison per board per report, and no repeated complete tuple.

**Construction.** On the zero path read the n-cycle on largest boards, its last three edges disjoint. A smaller m-board reads its own m-cycle in slots 1 through m and is omitted thereafter. Two positives always certify nonzero, and n zeros certify zero.

If the first positive is at j<n, call its edge e=(a,b) on a distinguished largest board. Among the last three slots, there is a later edge f=(c,d) disjoint from e: if j is already in the tail, use any later edge; otherwise at most two of the three can meet e. Orient the old cycle a,b,…,c,d,…,a. Replace f's component at its planned slot by a–c. The final tuple copies the marked row j, but substitutes b–d on the distinguished board. Both chords are fresh, and replacing e and f by those chords makes another Hamiltonian cycle on that board. The n rows other than j now contain that new cycle and all other boards’ original cycles, so if none produces a second positive the verdict is zero.

If the first positive is at n, all smaller cycles already reported zero. Copy the last tuple and add a comparison on one of its omitted smaller boards. Every live nonzero cut has spent its lie and reads one at the original slot n on its largest board; zero has also spent its lie and reads zero. No pre-final edit is needed.

**Sharpness.** The [fixed-opening obstruction](https://github.com/eliottcassidy2000/math/blob/af54da03731363869c4d5831ac74358c037d9d38/research/cross-band-endpoint-spare-slot-sharp-cover.md) leaves a blocked slot at 6→7, so zero pre-final edits cannot attain eight reports. On that slot's singleton-positive transcript, a final report must agree with the old comparison on the largest even-code spanning family and hit both endpoint singleton rivals in the smaller board. It must repeat the old tuple. In this note's cycle-on-both-boards opening, every slot 1 through 6 is blocked without an edit. The construction shows exactly one is enough. It uses a two-edge cycle switch instead of the arbitrary added functional of the [null padding atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/c67f869c048c9ba6526e7a8e387774f95dfdc142/abstract-concepts/cross-band-pooled-parity-padding-and-field-spreads.md). It does not show that literal Collatz cells realize the pooled reports.

**Replay.** Checks 503,428 cut/fault scenarios on two-board and four-board layouts for largest orders 6 through 11, including the one-component edit cap.

```js
function protocol(orders) {
 const n=Math.max(...orders), anchor=orders.indexOf(n), spare=orders.findIndex(m=>m<n);
 const edge=(a,b)=>(1<<a)|(1<<b), cyc=(m,j)=>edge(j,(j+1)%m);
 const order=[...Array.from({length:n},(_,j)=>j).filter(j=>![0,2,4].includes(j)),0,2,4];
 const opening=Array.from({length:n},(_,j)=>orders.map(m=>m===n?cyc(n,order[j]):j<m?cyc(m,j):0));
 const extra=(j)=>{
  const finish=opening[j].slice(), newRows=opening.slice(j+1).map(a=>a.slice());
  if(j===n-1){finish[spare]=edge(0,1);return [finish];}
  const e=order[j], k=order.findIndex((f,i)=>i>j&&!(cyc(n,e)&cyc(n,f)));
  if(k<0)throw Error("disjoint");
  const f=order[k];
  newRows[k-j-1][anchor]=edge(e,f);
  finish[anchor]=edge((e+1)%n,(f+1)%n);
  return [...newRows,finish];
 };
 return {opening,extra};
}
function replay(orders){
 const n=Math.max(...orders), {opening,extra}=protocol(orders);
 const parity=w=>{let b=0;while(w){b^=1;w&=w-1;}return b;};
 const scenarios=[[-1,0],...orders.flatMap((m,i)=>Array.from({length:(1<<(m-1))-1},(_,j)=>[i,j+1]))];
 let count=0;
 for(const [active,w] of scenarios)for(let fault=-1;fault<=n;fault++){
  const seen=new Set();let first=-1,hits=0,rows=opening,checked=0;
  for(let i=0;i<rows.length;i++){
   const r=rows[i],key=r.join(",");
   if(seen.has(key))throw Error("repeated tuple");
   seen.add(key);checked++;
   const bit=(active<0?0:parity(r[active]&w))^(i===fault?1:0);
   if(!bit)continue;
   if(++hits===2)break;
   first=i;
   rows=[...opening.slice(0,i+1),...extra(i)];
  }
  if(checked>n+1||(hits===2)!==(active>=0))throw Error("bad decision");
  if(first>=0&&first<n-1){
   let a=extra(first).slice(0,-1).flatMap((v,i)=>v.map((w,j)=>Number(w!==opening[first+1+i][j])));
   if(a.reduce((p,q)=>p+q,0)!==1)throw Error("over edit budget");
  }
  count++;
 }
 return count;
}
let total=0;
for(let n=6;n<=11;n++)for(let m=4;m<n;m++){total+=replay([n,m]);total+=replay([n,4,n,m]);}
if(total!==503428)throw Error('unexpected census');
```

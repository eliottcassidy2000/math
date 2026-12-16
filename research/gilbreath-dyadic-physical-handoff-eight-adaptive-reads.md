# Eight adaptive physical reads certify the dyadic handoff with one lie

The [fixed-bank theorem](https://github.com/eliottcassidy2000/math/blob/bc4e09acce1e77bea78545c0cfb00b986b77f074/research/gilbreath-dyadic-interior-handoff-exact-fixed-fault-price.md) needs nine named lower dyadic cells for one wrong report. **Eight adaptive reads suffice at every dyadic T≥8**, with no physical reread, and are **necessary at T=8**. This is the same certified {0,4} seed hull and the same terminal parity target. It does not assume arbitrary reported XORs.

## Eight-read protocol

Use addresses 0,…,8 scaled by T/8. A pair ij means the one named cell at horizontal position i and dyadic depth j−i, in scaled units. Begin by reading 01 and the four edges of the interior test cycle 24, 48, 86, 62.

- If the cycle parity is odd, it contains the one bad report. Therefore 01 is truthful. Query 13, 37, 78 and XOR these with 01, giving the true terminal parity along the path 0–1–3–7–8.
- If the cycle parity is even, all four cycle reports are truthful (one error cannot have even effect on a cycle). Read 12 and 02. If the resulting triangle 0–1–2–0 has even parity, 02 is truthful, and 02 XOR 24 XOR 48 gives the answer. If its parity is odd, the lie was spent on the triangle. Read 04 and XOR it with 48.

Every queried edge has dyadic length 1,2,4 in the displayed units. The odd first cycle branch uses eight cells; the even branch uses seven or eight. The first cycle shares no edge with the fallback path, though 01 was read before the branch. No apex or seed reads are used.

## Exact lower bound at T=8

The 20 legal named cells are all edges of lengths 1,2,4 on the nine vertices. On a fixed queried set Q, changing the signs of the underlying vertex bits toggles the reports by a cut. This preserves all feasibility and decision-tree depths (with a possible global flip of the requested terminal parity). Normalize the transcript by choosing a spanning forest and making the reports zero along its edges. What remains is precisely the vector of fundamental-cycle parities.

For each such state, the possible truthful transcripts are the normalized observations themselves if consistent, and their single-edge toggles if consistent. Consistency means all fundamental cycles have parity zero. If at least one such possibility exists and the terminals lie in different components, both terminal parities are possible; otherwise the forest path reads the terminal bit for each consistent possibility. This makes terminal states an exact test, without losing possibilities for the honest hypothesis. The minimax recursion below tries every unused edge, and requires both reply branches to succeed. It rejects depth seven and accepts eight. It also exhausts the explicit policy on all 512 seed assignments and all eight lie positions, plus the no-lie case.

The result improves the physical upper bound uniformly in T. The finite lower bound does not rule out seven at a wider T, and neither argument certifies that such a hull occurs on the prime tape.

## Replay (Node.js)
```js
function run(T,limit=9){
 const E=[];for(let h=1;h<T;h*=2)for(let i=0;i+h<=T;i++)E.push([i,i+h]);
 if(E.length>30)throw Error("small replay only");
 const table=new Map;
 function build(Q){
  if(table.has(Q))return table.get(Q);
  const p=new Int8Array(T+1).map((_,i)=>i),path=new Uint32Array(T+1);
  const fs=(v)=>{let c=0;while(v!==p[v]){c^=path[v];v=p[v];}return [v,c];};
  let C=[],L=[];
  for(let j=0;j<E.length;j++)if(Q>>j&1){
   const [u,v]=E[j],[u0,s]=fs(u),[v0,t]=fs(v),h=(1<<j)^s^t;
   if(u0!==v0){p[u0]=v0;path[u0]=h;}
   else{C.push(h);L.push(j);}
  }
  const x=fs(0),y=fs(T),end=x[0]===y[0]?x[1]^y[1]:-1;
  const cut=Array(E.length).fill(0);
  for(let j=0;j<C.length;j++)for(let i=0;i<E.length;i++)if(C[j]>>i&1)cut[i]|=1<<j;
  const pack={C,L,end,cut};table.set(Q,pack);return pack;
 }
 function parity(u){u^=u>>>16;u^=u>>>8;u^=u>>>4;return 0x6996>>(u&15)&1;}
 function canon(Q,R){const {C,L}=build(Q);let a=0;for(let j=0;j<C.length;j++)a|=parity(R&C[j])<<L[j];return a;}
 function terminal(Q,R){
  const {C,L,end,cut}=build(Q);let d=0;for(let j=0;j<C.length;j++)d|=(R>>L[j]&1)<<j;
  let out=d===0?(end<0?3:1<<(parity(R&end))):0;
  for(let i=0;i<E.length&&out!==3;i++)if((Q>>i&1)&&d===cut[i]){
   out|=end<0?3:1<<parity((R^(1<<i))&end);
  }
  return out!==3;
 }
 const memo=new Map;
 function go(Q,R,d){
  if(terminal(Q,R))return true;if(!d)return false;
  const k=[Q,R,d].join();if(memo.has(k))return memo.get(k);
  for(let i=0;i<E.length;i++)if(!(Q>>i&1)){
   const N=Q|1<<i,a=canon(N,R),b=canon(N,R|1<<i);
   if(go(N,a,d-1)&&go(N,b,d-1)){memo.set(k,true);return true;}
  }
  memo.set(k,false);return false;
 }
 const out=[];for(let d=2;d<=limit;d++){const a=go(0,0,d);out.push([d,a,memo.size,table.size]);if(a)break;}
 return out;
}
for(let bits=0;bits<512;bits++)for(let lie=0;lie<=8;lie++){
 const b=i=>bits>>i&1,seen=new Set;let n=0;
 function read(i,j){const k=[i,j].join();if(seen.has(k))throw Error("reread");seen.add(k);return b(i)^b(j)^(++n===lie);}
 const a=read(0,1),c=read(2,4),d=read(6,8),e=read(2,6),f=read(4,8);
 let out;
 if(c^d^e^f)out=a^read(1,3)^read(3,7)^read(7,8);
 else{
  const g=read(1,2),h=read(0,2);
  out=(a^g^h)?read(0,4)^f:h^c^f;
 }
 if(out!==(b(0)^b(8))||n>8)throw Error("policy");
}
const r=run(8,8);
if(r.at(-2)[0]!==7||r.at(-2)[1]||r.at(-1)[0]!==8||!r.at(-1)[1])throw Error("minimax");

console.log("verified");
```

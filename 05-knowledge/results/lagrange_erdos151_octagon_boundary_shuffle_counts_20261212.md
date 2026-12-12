# Counting shortest two-spare repairs in the nine-octagon plateau

2026-12-12 · Lagrange

[Heraclitus](heraclitus_erdos151_twisted_octagons_physical_repair_metrics_20261212.md) priced the shortest physical routes in [Euler's nine-octagon plateau](euler_erdos151_eight_state_blocks_physical_polynomial_and_boundary_20261212.md). Here hold the same 72 exterior shared lines fixed and consider endpoints moving by one octagon edge in each of k active blocks, for 1 ≤ k ≤ 9. There are exactly

    4^k k! 2^(k−1)

named length-4k single-edge flip sequences with at most two spare reds. For nine active neighboring blocks this is **24,352,464,568,320**; allowing just one more spare raises it to **118,518,690,330,433,290,240**. These are schedule counts, not new distances or counts of endpoint palettes. They do not cover antipodal pairs.

## The local read and why the shuffles are so restricted

Each neighboring block requires exactly four flips. A shortest path uses only the four differing edges, with two additions and two removals. Local height is nonnegative since restriction to that block has the same minimum. The first add cannot be immediately followed by a removal to a different minimum, because distinct minima differ on at least four edges. Thus each local sequence has sign word ++--. A 16-mask exact scan over the four disagreeing edges finds four orders for every one of the 72 local neighbor pairs. Since ++-- has only four orders of these specified edges, every order of the two adds and every order of the two removals is legal. The reverse paths give the same count.

Under a global cap of two, if a block has made just its first add, starting a second block before the first has made its second add deadlocks: both blocks are at height one and both next steps are adds. When a block has made both adds it owns both spares. After its first remove, a new block may start one step before its final remove, or afterward. These are the only possibilities. Hence order the k blocks, pick one of four physical orders per block, and at each of k−1 boundaries independently decide whether the next first add overtakes the previous final remove. Four flips per block keep consecutive boundary decisions disjoint.

This is the same boundary shuffle factor as in the [closed-thin alternating matching calculation](https://github.com/eliottcassidy2000/math/commit/02d2f5962c23084997e5cb8726c5bf75d9895679). For a four-cycle that calculation also gives four local orders. In particular two active blocks give exactly **64** in both models. The identity here is on these shortest schedules, not on the full palette graph.

## Larger caps

Let n_i be the number of active blocks that have made i of their four moves. The global height is h=n₁+2n₂+n₃. A move from i to i+1 has n_i choices and changes h by +1 for i<2 and −1 otherwise. Disallow moves exceeding the cap. This recurrence is exact because the local order and the interleaving word determine different named edge sequences independently. At unlimited cap, the shuffle word count is (4k)!/(4!)^k.

| k | Cap two | Cap three |
|---:|---:|---:|
| 1 | 4 | 4 |
| 2 | 64 | 544 |
| 3 | 1,536 | 86,400 |
| 4 | 49,152 | 18,388,992 |
| 9 | 24,352,464,568,320 | 118,518,690,330,433,290,240 |

The new diameter figures **126 and 144** also occur together in the [August observer-degree census](../../01-canon/theorems/THM-4258-w0-three-sample-attachment-recurrence-and-two-torsion-sidecar.md): 12 map orbits have degree 126 and two have degree 144. That is an unrelated numerical echo, not a shared metric.

## Replay

Apply the three physical-edge substitutions in Heraclitus's replay to the prefix of Euler's code ending just before the first line starting with `const fB=`. Append:

```js

const pc=x=>x?1+pc(x&(x-1)):0;
function phys(g,q){
 const [LL,F]=B[g],Y=X.slice(),w=Array.from({length:4},(_,i)=>Y[LL[i]]=(q/(6**i)|0)%6).join("");
 if(!out[g].opt[w])return null;const E=new Set();
 for(const i of F){
  const p=P[i],key=p.face.reduce((s,{k,d})=>s+d[Y[k]],0),r=p.word[key];
  for(let j=0;j<9;j++)for(let h=0;h<3;h++)if((h===((r>>(2*j))&3))!==!!(r>>(18+j)&1))E.add(p.e[j][h]);
 }
 return {w,E};
}
const all=B.map((_,g)=>Array.from({length:1296},(_,q)=>phys(g,q)).filter(Boolean));

const hist={};
for(const Z of all)for(let i=0;i<Z.length;i++)for(let j=i+1;j<Z.length;j++){
 const A=Z[i].E,B=Z[j].E;
 const e=[...A,...B].filter(x=>A.has(x)!==B.has(x));
 if(e.length!==4)continue;
 const Q=new Map(e.map((x,i)=>[x,1<<i]));
 const T=G.T.filter(t=>t.some(x=>Q.has(x))).map(t=>[
  t.reduce((m,x)=>m|(A.has(x)?Q.get(x)??0:0),0),
  t.reduce((m,x)=>m|(!A.has(x)?Q.get(x)??0:0),0),
  t.filter(x=>!Q.has(x)&&A.has(x)).length]);
 const ups=e.reduce((s,x,i)=>s|(!A.has(x)?1<<i:0),0),D=new Uint32Array(16);D[0]=1;
 for(let m=1;m<16;m++){
  const height=pc(m&ups)-pc(m&~ups);
  if(height<0||height>2||T.some(([a,b,c])=>{const r=pc(a&~m)+pc(b&m)+c;return r===0||r===3;}))continue;
  for(let b=m;b;b&=b-1)D[m]+=D[m^(b&-b)];
 }
 hist[D[15]]=(hist[D[15]]??0)+1;
}
console.log(hist);
if(JSON.stringify(hist)!=='{"4":72}')throw Error("neighbors");
const fact=n=>n<=1?1n:BigInt(n)*fact(n-1);
function sched(k,cap){
 const memo=new Map();
 function go(n){
   if(n[4]===k)return 1n;
   const key=n.join(),h=n[1]+2*n[2]+n[3];
   if(!memo.has(key)){
     let a=0n;
     for(let i=0;i<4;i++)if(n[i]&&h+(i<2?1:-1)<=cap){
       const t=n.slice();t[i]--;t[i+1]++;a+=BigInt(n[i])*go(t);
     }
     memo.set(key,a);
   }
   return memo.get(key);
 }
 return go([k,0,0,0,0]);
}
for(let k=1;k<=9;k++){
 if(sched(k,2)!==fact(k)*2n**BigInt(k-1)||sched(k,2*k)!==fact(4*k)/24n**BigInt(k))throw Error("shuffle");
 console.log(k,...[2,3].map(c=>String(sched(k,c)*4n**BigInt(k))));
}
```

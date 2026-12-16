# One false flag lowers the sharp queried cap to 181

Freeze the two 561-reserve count profiles from the [two-false-flag stock frontier](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md), but vary how many of the six guards at sites 64 and 70 can be read. The stock itself still exists. In the abstraction below every other relevant flag is readable. Let (a,b) be the two readable guard counts, from zero through three. With at most **one arbitrary wrong flag**, the best possible depths on the two frozen profiles are **five adaptive, six fixed** and the least physical queried cap for either is **181**. At most two lies instead gives the [nine-read cap 197](https://github.com/eliottcassidy2000/math/blob/80329d67ee7b7ccd99ae8edaa9442d9d32f81190/research/gilbreath-shift-fifteen-561-reserve-sharp-read-cap-197.md). This does not optimize over count profiles feasible only at one false flag or over other base CRT classes.

## Exact one-lie availability slices

Rows a, columns b; adaptive/fixed; – means the full available menu fails.

| A | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| 0 | – | – | – | 7/9 |
| 1 | – | – | 7/8 | 7/8 |
| 2 | – | 5/7 | 5/7 | 5/7 |
| 3 | 5/6 | 5/6 | 5/6 | 5/6 |

| B | 0 | 1 | 2 | 3 |
|---|---:|---:|---:|---:|
| 0 | – | – | – | 6/8 |
| 1 | – | – | 6/7 | 6/7 |
| 2 | – | 7/7 | 5/6 | 5/6 |
| 3 | 7/9 | 7/7 | 5/6 | 5/6 |

A useful contrast: the minimum five-read plan can work with three readable guards in profile A, but requires four in profile B, although B wins at two lies. The replay includes the zero- and two-lie slices as well. The [pair-core proof](https://github.com/eliottcassidy2000/math/blob/c1a29c69dd858ebf37fc9ee6f75ff5a04c7409d6/research/ramanujan-gilbreath-fixed-flag-pair-cores.md) certifies that each live conflicting pair is an obstruction and there are no larger minimal obstructions. The greedy balancing proof for a single pair applies to the complete read menu: the size-three demand for the 64–70 symmetric difference cannot be met below 181 in either frozen bank. Those six physical guards are singleton primes above 170.

## Physical witness at 181

Use profile A. Put guards 173,179,181 at 64. For the ten small double hits, the explicit list (prime, smaller site) is [[167,1],[163,1],[157,1],[151,2],[149,2],[137,2],[139,3],[131,3],[127,37],[113,37]]. This places primes 113 and 127 at 37. In the stock assignment fill all remaining singleton demands with the next primes in their ordinary order, as in the pinned 561 assignment. The list uses legal residues and does not overfill any site; hence storage still ends at 4297.

Read from the two triples {41,113,127} and {173,179,181}. Exactly one triple is all ones in each of the worlds with kill masks 12 or 14; both triples are zero in every other dangerous world. The outputs are class 1 for masks 12/14 and class 4 otherwise. Read two flags in each triple. If all are zero, take class 4. Two ones in a single triple give class 1. Exactly one observed one calls for the third flag in its triple, whose answer settles the choice; one one in each triple cannot arise within one lie of a dangerous world. This is the small disjoint-petal policy, realized here without identifying different slot labels. Harmless worlds can be answered arbitrarily when no dangerous world is compatible. Reading both complete triples nonadaptively also works. The replay supplies exact lower bounds even when all other row coordinates are admitted.

The [two-batch erasure recurrence](https://github.com/eliottcassidy2000/math/blob/299ffc7c6580b007cfcd7d5771a097674cafe2a6/research/sunflower-erasure-only-exact-batch-recurrence.md) prices a different failure mode: equalizing independent probes can be optimal, but physical CRT slot reservations need not be symmetric across the two profiles. An outright preselected surviving class from a [different base CRT class](https://github.com/eliottcassidy2000/math/blob/6b2f372286dbd119ca8ed0e1b1e9a786faee37be/research/gilbreath-shift-fifteen-560-reserves-with-zero-flags.md) can avoid read costs altogether. None of these results guarantees prime endpoints.

## Standalone replay

Worlds are the exact size-four supports from the pinned frontier, not all arbitrary four-prime sets. Synthetic labels are the inherited physical slots. The adaptive recursion keeps disjoint lie-count layers; constant columns can be skipped. After each query, branches distribute worlds between the current layer and the layer for one additional lie. Fixed reads use the pair distance test. The value 99 indicates impossible.

```js
function depths(A,omit,t,e=0){
 const L=[...new Set(A.flatMap(w=>w.s))].filter(q=>!omit.includes(q)); const mask=(1<<A.length)-1;
 const counts=new Map;
 for(const q of L){const b=A.reduce((m,w,i)=>m|(+w.s.includes(q)<<i),0);counts.set(b,1+(counts.get(b)||0))}
 const G=[...counts].filter(([m,c])=>m!==mask&&m!==0);let base=1;
 const step=G.map(([m,c])=>{const v=base;base*=c+1;return v;});
 const bad=Array(1<<A.length).fill(false);for(let m=0;m<bad.length;m++)bad[m]=A.reduce((f,w,i)=>f|((m>>i&1)?w.f:0),0)===15;
 const cache=new Map;
 function dp(W,b,e){
  if(!bad[W.reduce((a,c)=>a|c,0)])return 0;
  const k=W.join(",")+"/"+b+"/"+e;if(cache.has(k))return cache.get(k);
  let ans=99;
  for(const [i,[m,c]] of G.entries())if(Math.floor(b/step[i])%(c+1)){
   let v=b-step[i],X=W.map((x,j)=>(x&m)|((W[j-1]??0)&~m)),Y=W.map((x,j)=>(x&~m)|((W[j-1]??0)&m));
   let d=dp(X,v,e);if(d+1>=ans)continue;d=Math.max(d,dp(Y,v,e));if(d+1>=ans)continue;
   if(e)d=Math.max(d,dp(W,v,e-1));if(d+1<ans)ans=d+1;
  }
  cache.set(k,ans);return ans;
 }
 const ad=dp([mask,...Array(t).fill(0)],base-1,e);
 const E=[];
 for(let i=0;i<A.length;i++)for(let j=0;j<i;j++)if((A[i].f|A[j].f)===15)E.push(L.reduce((m,q,h)=>m|((A[i].s.includes(q)!==A[j].s.includes(q))<<h),0));
 const pop=v=>{let j=0;for(;v;v&=v-1)j++;return j;};let fixed=99;
 if(E.every(w=>pop(w)>=2*t+e+1))for(let m=0;m<1<<L.length;m++){
  let k=pop(m);if(k<fixed&&E.every(w=>pop(w&m)>=2*t+e+1))fixed=k;
 }
 return [ad,fixed];
}
const worlds=[[{"s":[3,11,31,10000],"f":7},{"s":[3,41,10200,10201],"f":12},{"s":[3,10400,10401,10402],"f":14},{"s":[3,10500,10501,10502],"f":3},{"s":[5,17,10900,10901],"f":5}],[{"s":[3,41,10200,10201],"f":12},{"s":[3,5,11,10300],"f":13},{"s":[3,10400,10401,10402],"f":14},{"s":[3,10500,10501,10502],"f":3},{"s":[5,17,10900,10901],"f":5}]];
const expected=[[[[99,99],[3,3],[3,3],[3,3]],[[2,2],[2,2],[2,2],[2,2]],[[2,2],[2,2],[2,2],[2,2]],[[2,2],[2,2],[2,2],[2,2]]],[[[99,99],[99,99],[99,99],[7,9]],[[99,99],[99,99],[7,8],[7,8]],[[99,99],[5,7],[5,7],[5,7]],[[5,6],[5,6],[5,6],[5,6]]],[[[99,99],[99,99],[99,99],[99,99]],[[99,99],[99,99],[99,99],[99,99]],[[99,99],[99,99],[99,99],[11,13]],[[99,99],[99,99],[10,12],[10,12]]],[[[99,99],[2,2],[2,2],[2,2]],[[3,3],[2,2],[2,2],[2,2]],[[3,3],[2,2],[2,2],[2,2]],[[3,3],[2,2],[2,2],[2,2]]],[[[99,99],[99,99],[99,99],[6,8]],[[99,99],[99,99],[6,7],[6,7]],[[99,99],[7,7],[5,6],[5,6]],[[7,9],[7,7],[5,6],[5,6]]],[[[99,99],[99,99],[99,99],[99,99]],[[99,99],[99,99],[99,99],[99,99]],[[99,99],[99,99],[99,99],[10,12]],[[99,99],[99,99],[11,12],[9,11]]]];
let idx=0;
for(const A of worlds)for(const t of [0,1,2]){
 const got=[];
 for(let a=0;a<=3;a++){
  const row=[];
  for(let b=0;b<=3;b++)row.push(depths(A,[...Array.from({length:3-a},(_,i)=>10400+i),...Array.from({length:3-b},(_,i)=>10500+i)],t));
  got.push(row);
 }
 if(JSON.stringify(got)!==JSON.stringify(expected[idx++]))throw Error("availability table");
}
const omit=[10000,10500,10501,10502,10900,10901];
if(depths(worlds[0],omit,1).join()!=="5,6")throw Error("physical menu");
```

# Two named bits price each binary-lane cooling edge

This sharpens the [one-bit gate charge](https://github.com/eliottcassidy2000/math/blob/c6db6a5186b0271cb75f8ba3ce0b3a05170ebeed/research/littlewood-gilbreath-binary-lane-gate-cost-and-persistent-spike.md) in the [exact binary-lane decimation](https://github.com/eliottcassidy2000/math/blob/f17d81d000b58b458bc59ac63ebbe7c091329fdc/research/littlewood-gilbreath-depth122-binary-lane-exact-xor-and-gated-odd-lane.md). It keeps named parities, not a distributional assumption.

Let a,b be integer-lane parents with nonnegative values of known parities p,q and parity-aligned caps A,B. Between them is a certified binary gate g. The double step is ||a−g|−|b−g||. Put c(g,r)=g+(g XOR r). Its **exact local maximum** over the two independent capped sets is

    max(p XOR q, A−c(g,q), B−c(g,p)).

Indeed the minimum of |a−g| is p XOR g, attained at the least allowed a, and its maximum is max(p XOR g,A−g). Apply the same two endpoint rules to b and take the larger of the two cross-differences of extrema. Taking both minima gives the parity floor. The floor does not mean a hot path can start there: each floor has height at most one, and all edge charges are nonnegative. Therefore a hot bound at depth t is always an initial capped height minus the total charge of a named backward path. A zero-cost edge specifically requires both a zero gate and an even *other* parent. The parity of the chosen parent then agrees with the child's parity. Both gate and integer-lane parity evolve by XOR; the two summands of c are thus known Pascal bits. Iterating gives a globally safe upper envelope, but not a claim that independent local maximizers can all be attained on overlapping cones.

## A real-prime test, including unread heights

The 578 consecutive primes from 9,465,749 through 9,474,841 give 577 normalized half-gaps. At depth 64, the even lane is binary. Number odd-lane sites from zero; the five hot sites are

    positions: 89,91,93,95,99
    heights:   15,10,3,3,2.

Actual collapse takes 13 additional double steps. The two-bit envelope, even using the exact five caps but not the later integer heights, takes 21; the earlier one-bit envelope takes 62. At 21 steps the one-bit bound still permits 22 hot sites and height 10.

Now reveal none of the five heights, only their parities and the common cap 16. Keep the sites of known height 0 or 1 and the whole gate lane. The two-bit certificate takes 39 double steps instead of 68. Exhausting all 32 fixed choices of which hot heights to read gives the following exact minimum **for this envelope**:

| Number of exact hot-height reads | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| Certified double steps | 39 | 26 | 26 | 22 | 21 | 21 |

The unique best single read is the *small* height 2 at site 99, not the height 15. The best three read sites are 91,95,99; the best four omit 89. This is a concrete reason not to spend exact reads on the tallest cells first. All statements start at a certified depth-64 lane of this finite window, not the rooted prime-2 wall. A rooted application still has to prove the binary-lane premise on the same allowed histories that supply the parities.

## Exact replay

```js
function prime(n) {
  if (n < 2 || !(n & 1)) return n === 2;
  for (let d = 3; d*d <= n; d += 2) if (n%d === 0) return false;
  return true;
}
function step(x) { return x.slice(1).map((v,i) => Math.abs(v-x[i])); }
const ps = [];
for (let x=9465749; x<=9474841; x+=2) if (prime(x)) ps.push(x);
if (ps.length !== 578 || ps[0] !== 9465749 || ps.at(-1) !== 9474841)
  throw Error("primes");
let row=ps.slice(1).map((p,i)=>(p-ps[i])/2);
for (let i=0; i<64; i++) row=step(row);
const e0=row.filter((_,i)=>!(i&1)), odd=row.filter((_,i)=>i&1);
if (e0.length !== 257 || odd.length !== 256 || e0.some(x=>x>1))
  throw Error("binary lane");
if (odd.flatMap((v,i)=>v>1?[[i,v]]:[]).join() !== "89,15,91,10,93,3,95,3,99,2")
  throw Error("hot sites");
function replay(coarse) {
  let e=e0.slice(), W=odd.slice(), U=W.map(x=>coarse&&x>1 ? 16-(x&1) : x);
  let V=U.slice(), times=[null,null,null], oldAt21;
  const c=(g,r)=>r+2*g*(1-r);
  for (let t=0; W.length; t++) {
    for (const [k, a] of [W,U,V].entries())
      if (times[k]===null && a.every(x=>x<=1)) times[k]=t;
    if (t===21) oldAt21=[V.filter(x=>x>=2).length,Math.max(...V)];
    if (times.every(x=>x!==null)) return {times,oldAt21};
    let nextW=[],nextU=[],nextV=[];
    for (let i=0; i+1<W.length; i++) {
      let g=e[i+1],a=U[i],b=U[i+1],p=a&1,q=b&1;
      nextW.push(Math.abs(Math.abs(W[i]-g)-Math.abs(W[i+1]-g)));
      nextU.push(Math.max(p^q,a-c(g,q),b-c(g,p)));
      nextV.push(Math.max(1,Math.max(V[i],V[i+1])-g));
      if (nextW[i]>nextU[i] || nextU[i]>nextV[i]) throw Error("cap");
    }
    e=e.slice(1).map((v,i)=>v^e[i]);
    [W,U,V]=[nextW,nextU,nextV];
  }
}
const exact=replay(false), coarse=replay(true);
if (exact.times.join()!=="13,21,62" || exact.oldAt21.join()!=="22,10" ||
    coarse.times.join()!=="13,39,68") throw Error(JSON.stringify({exact,coarse}));

function cert(mask,uniform=16){
 let e=e0.slice(), i0=0, a=odd.map((v,i)=>v<2?v:((mask>>(i0++))&1)?v:uniform-(v&1));
 for(let t=0;a.length;t++){
  if(a.every(v=>v<=1))return t;
  a=a.slice(1).map((v,i)=>{const g=e[i+1],p=a[i]&1,q=v&1;return Math.max(p^q,a[i]-(g+(g^q)),v-(g+(g^p)));});
  e=e.slice(1).map((v,i)=>v^e[i]);
 }
}
const stats=Array.from({length:6},()=>({time:Infinity,mask:[]}));for(let m=0;m<32;m++){
 const k=m.toString(2).replace(/0/g,"").length,t=cert(m);
 if(t<stats[k].time)stats[k]={time:t,mask:[m]};else if(t===stats[k].time)stats[k].mask.push(m);
}
const W=[39,26,26,22,21,21], masks=[[0],[16],[17,18,20,24],[26],[30],[31]];
if(String(stats.map(x=>x.time))!==String(W)||JSON.stringify(stats.map(x=>x.mask))!==JSON.stringify(masks))throw Error("read tradeoff");
for(let A=0;A<=45;A++)for(let B=0;B<=45;B++)for(let g=0;g<=1;g++){
 let top=0;for(let a=A&1;a<=A;a+=2)for(let b=B&1;b<=B;b+=2)top=Math.max(top,Math.abs(Math.abs(a-g)-Math.abs(b-g)));
 const p=A&1,q=B&1;
 if(top!==Math.max(p^q,A-g-(g^q),B-g-(g^p)))throw Error([A,B,g]);
}
```

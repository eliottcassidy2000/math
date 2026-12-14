# One-erasure Pascal protection: 56 lanes suffice, and repairing the old witness needs at least eight more

On the same 84,047 tape, a meet-closed set of **56 lanes** certifies at least **35 paid drivers after any one lane is lost**. With all 56 reads the certified floor is 39. This is a protected upper bound, not a claimed optimum. The universal lower bound is 37 lanes from the [single-erasure obstruction](https://github.com/eliottcassidy2000/math/blob/49c7083cbbfe0a097c53aea5acb14fd61ac23645/research/fermat_pascal_optimal_lane_fibers_and_single_erasure_20261214.md). The stronger **43-lane lower bound** below applies if the read-set must contain the earlier 35 lanes.

## Why a new lane can repair at most two units of the old guarantee

Take any meet-closed read-set Q. By the [bucket identity](https://github.com/eliottcassidy2000/math/blob/05b7b6b1b66a4b1ff7fdd3641fbe41b07d515261/research/gilbreath_pascal_information_equality_meet_closed_buckets_20261214.md), fixing its complete syndrome partitions output coordinates into buckets of fixed parity, plus a possible unconstrained zero-trace group. The kernel of the old measurement is spanned by vectors of weight two (pairs within the same nonzero bucket), and weight one (unconstrained coordinates).

Erase any specified old lane. Choose a value of that erased bit that gives the lowest old completion weight w, before taking additional reads. Fix that value for the rest of the construction. Add t distinct new lane reads anywhere, without assuming the enlarged set is meet-closed. Their linear functionals restricted to the old kernel have rank t, since the full collection of distinct Pascal rows is independent. Therefore choose t of the weight-at-most-two kernel generators whose images are a basis. Starting from an old minimum-weight completion of weight w, correct the t new bits by at most t such generators. The full new transcript still has a completion of weight at most w+2t. It need not be the same completion for different erased lanes.

For the previous witness, losing lane 40 or lane 248 gives w=19, so keeping that read-set requires t≥8 to guarantee 35, irrespective of where the added lanes are or how adaptively they are chosen after the erasure. This excludes further small repairs of the old witness, not new 37-through-42-lane layouts.

## Exact 56-lane replay

The supplied witness was found by adding a lane together with all required meets and then removing redundant lanes. On any meet-closed candidate, apply the inverse of its own triangular zeta matrix to the observed syndrome to read the bucket parities. Losing a given input bit makes exactly one inverse column optional, so the protected floor is the smaller of the two corresponding odd-bucket counts, minimized over every lane. The program checks meet closure, all 56 erasures, and independently checks the un-erased count from the actual output vector. It retains the separate old-wall and suffix-cap premises of the calibrated example; it is not a new all-depth prime estimate.

```js

const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];


const initQ=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511];
const pc=x=>{let j=0;for(;x;x&=x-1n)j++;return j;};
function score(Q){
 const s=Q.length;let y=0n;const rows=[];
 for(let i=0;i<s;i++){
  let f=1n<<BigInt(i),u=Q[i];for(let j=0;j<i;j++)if((u&Q[j])===Q[j])f^=rows[j];
  rows.push(f);
  let r=lane[u];for(let j=0;j<i;j++)if((u&Q[j])===Q[j])r^=Number((y>>BigInt(j))&1n);
  if(r)y|=1n<<BigInt(i);
 }
 const C=Array(s).fill(0n);
 for(let i=0;i<s;i++)for(let j=0;j<=i;j++)if((rows[i]>>BigInt(j))&1n)C[j]|=1n<<BigInt(i);
 const raw=pc(y),vals=C.map((m,i)=>pc(y^m)),guar=Math.min(raw,...vals);
 return {raw,guar,worst:Q.filter((x,i)=>vals[i]===guar)};
}

const Q=[0,2,8,9,10,24,26,28,30,32,34,40,41,42,56,57,58,72,73,74,104,106,120,122,168,170,184,185,186,187,232,248,249,250,251,252,253,254,255,264,265,280,282,284,286,296,312,313,328,329,504,505,507,508,509,511];
if(!Q.every(x=>Q.every(y=>Q.includes(x&y))))throw Error("not meet-closed");
const r=score(Q);
if(Q.length!==56||r.raw!==39||r.guar!==35||score(initQ.slice().sort((a,b)=>a-b)).guar!==19)throw Error("fixture");
const weights=new Map(Q.map(v=>[v,0]));
for(let u=0;u<L;u++){
 const above=Q.filter(v=>(u&v)===u);
 if(above.length){const low=above.reduce((a,b)=>a&b);weights.set(low,weights.get(low)^row[u]);}
}
if([...weights.values()].reduce((a,b)=>a+b,0)!==39)throw Error("bucket check");
console.log({r,lanes:Q});

```

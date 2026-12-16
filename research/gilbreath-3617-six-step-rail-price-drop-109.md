# Six-step deletion rail: exact through 125, and the price drops at 109

Extend the [unit-propagation proof through 75](https://github.com/eliottcassidy2000/math/blob/ff051dc8ccafbb09db1b1b39ed1bac6bb7dbff1f/research/gilbreath-3617-six-step-deletion-rail-cost.md) and the [wrapped staircase dual](https://github.com/eliottcassidy2000/math/blob/2caea5f341067fdfd74aa0adb5002b98aa68b0f7/research/gilbreath-3617-33-deletion-staircase-dual.md). Here R_k={6,12,…,6k} mod 452 is the **named** deletion set in the fixed equal-ratio p=3617 wheel. The exact optimal repair cost is:

- **2k+1 for 1≤k≤108;**
- **2k for 109≤k≤125.**
- For 126≤k≤225 the bounds narrow to **2k−1 through 2k**.

At k=109, the paired tiles alone begin to cover the last hanging lane-5 contact. The type-1 tile for site 6r has address 6r+9 and lane-5 displacement 187. At r=k−108, its lane-5 output is 6(k−108)+196, which is 6k−452. For every k≥109 this r is already in the run. No other endpoint is left, so we save the boundary tile at every later k too.

For 76≤k≤109 use lanes 0 and 6 as the named dual: there are 2k live contacts, and no tile meets two. In a 2k-tile candidate exactly one choice per slot must cover all other contacts. The [prior propagation code](https://github.com/eliottcassidy2000/math/blob/ff051dc8ccafbb09db1b1b39ed1bac6bb7dbff1f/research/gilbreath-3617-six-step-deletion-rail-cost.md) rejects 76 through 108 without branching. For 110≤k≤125 use lanes 0 and 7 instead, omitting the first site in lane 7, which the prefix covers. This is a 2k−1 slot bank; propagation rejects all sixteen equality cases without branching. For later k the same two lanes still give the stated lower bound, but their initial propagation need not close.

## Replay changes

In the linked `exact(k)`, use `R=Array.from({length:k},(_,i)=>mod(6*(i+1)))`. Define `J=k<=109?6:7` and use these two slot/obligation loops:

```js
for(const x of R)for(const j of [0,J])if(!F[j].includes(x))
 D.push(Array.from({length:7},(_,i)=>i*452+mod(x-S[i][j])));
for(const x of R)for(let j=1;j<8;j++)if(j!==J&&!F[j].includes(x))
 a.push([j,x]);
```

The original check for duplicate tiles when constructing the slot dictionary certifies the independence assumption. Replay the same algorithm as follows:

```js
for(let k=76;k<=225;k++){
 const R=Array.from({length:k},(_,i)=>mod(6*(i+1)));
 const U=R.flatMap(x=>[[5,x],[1,mod(x+9)]]);
 if(k<109)U.push([6,mod(6*k-198)]);
 const H=new Set(U.flatMap(([i,x])=>S[i].map((d,j)=>452*j+mod(x+d))));
 if(R.some(x=>F.some((f,j)=>!f.includes(x)&&!H.has(452*j+x))))
  throw Error("upper "+k);
 if(k<=125){
  const r=exact(k);
  if(r.nodes!==1||(k===109?r.answer?.length!==218:r.answer!==null))
   throw Error(JSON.stringify(r));
 }
}
```

This is a near-minimum repair tariff, not a new uniqueness claim (already settled at this ratio), nor a consecutive-prime bound.

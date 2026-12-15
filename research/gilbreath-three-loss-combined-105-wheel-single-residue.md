# A combined 105-wheel pencil isolates one residue class for short odd three-loss spans

This strengthens the [prime pair-span argument](https://github.com/eliottcassidy2000/math/blob/3171171f95ad37dcabd47ce1cd7689c7ffd31858/research/gilbreath-three-loss-actual-prime-span-pair-wheel.md) in a different direction from the [ordered-pair synchronization](https://github.com/eliottcassidy2000/math/blob/86a9f430b82000dcc5b75a7c8ef642abdfed5f0c/research/gilbreath-three-loss-ordered-prime-pair-synchronization.md): every hypothetical odd first failure with a three-unit route using only primes below **191263221309169293748774** must have plateau height **H≡−2 mod 105**. It does not eliminate that residue.

On the certified support each actual gap is 2(1+Ht) with t≥0, and the prime vertices are above 37. The factor cutoff implies H is a unit modulo 105. For fixed H mod 105 the graph vertices are the 48 units and the x→y edge has cost the least t≥0 with y−x≡2(1+Ht) mod 105. Any actual gap cost dominates this edge cost. For all 47 unit classes H other than −2, every cycle has mean cost at least 4/5. The finite certificate below uses a vertex potential: after relaxation the transformed costs 5t−4 plus potential differences are nonnegative on all edges, so every cycle sums to a nonnegative number. The bound is sharp among the 47 classes: the recorded 25-edge cycle for H≡88 has total cost 20. The exceptional class can alternate t=0,1 starting from x≡−1, with the two vertices −1,1, so its cycle cost remains 1/2.

Erase closed subwalks from a path of L actual gaps. The residual simple path has at most 47 edges of nonnegative cost. Thus its total quotient sum is at least ceil((4L−188)/5). Use L=345744867380 and H≥345744867421 from the ranked-row cutoff. The physical span is ≥2L+2H ceil((4L−188)/5), proving the stated fence outside one class. The cyclic witnesses are about the finite wheel only, not realizable prime gaps.

```js
const W=105, U=Array.from({length:W},(_,i)=>i).filter(i=>i%3&&i%5&&i%7);
for(const H of U){
  if(H===103)continue;
  const t=U.map(x=>U.map(y=>{
    for(let u=0;u<W;u++)if((x+2*(1+H*u))%W===y)return u;
    throw Error("non-unit H");
  }));
  let a=U.map(()=>0);
  for(let k=0;k<U.length;k++)
    a=U.map((y,j)=>Math.min(a[j],...U.map((x,i)=>a[i]+5*t[i][j]-4)));
  for(let i=0;i<U.length;i++)for(let j=0;j<U.length;j++)
    if(a[j]>a[i]+5*t[i][j]-4)throw Error("negative-cycle certificate failed");
}
const z=[1,0,1,0,4,0,1,0,1,0,1,0,1,0,2,1,0,1,0,2,2,1,0,1,0];
let x=1,s=0; for(const t of z){x=(x+2*(1+88*t))%W;s+=t;if(!U.includes(x))throw Error("nonunit");}
if(x!==1||s!==20||z.length!==25)throw Error("cycle");
const L=345744867380n, q=345744867421n, T=(4n*L-188n+4n)/5n;
if(2n*L+2n*q*T!==191263221309169293748774n)throw Error("span");
```

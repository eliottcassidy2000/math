# Exactly 347 new ordinary center conditions at distance 192

For the specified 888-read multiset (24 copies of the distance-eight increment), after the 72 mask-584 centers are forced, **the minimum number of additional ordinary center conditions is 347 on each rail**. This closes the 159–347 bracket of [the center-reuse census](https://github.com/eliottcassidy2000/math/blob/d4f61c71be68b98985ef3aad3f36d821d2497830/research/collatz-mask-584-forced-centers-cross-mask-reuse.md). Its greedy primal witness remains unchanged; the lower bound below is an integer certificate requiring no solver.

It applies to that multiset, with primes outside the finite exceptional set where distinct centers might accidentally share a prime. It does not minimize over all 888-read codes or price a square-root crop.

## Nine weighted mask demands

After using as many distinct products as useful from the forced centers, give masks {3,5,9,386,72,208,48} weight 2, masks {36,768} weight 1, and all others weight 0. The outstanding weighted demand is **870** on either rail. Give a fresh center capacity 2 plus the positive part of its actual weighted inventory minus 2. Across *all* remaining centers the total of these positive parts is **177**. For any selection of n new centers, even counting every product they supply whether used or not, their total weighted coverage is therefore at most 2n+177. Thus
```
870 ≤ 2n+177,  so n ≥ ceil(693/2)=347.
```
The [original greedy check](https://github.com/eliottcassidy2000/math/blob/d4f61c71be68b98985ef3aad3f36d821d2497830/research/collatz-mask-584-forced-centers-cross-mask-reuse.md) supplies 347. The proof uses a single scarce-stock charge, similar in form to the [terminal stock inequalities](https://github.com/eliottcassidy2000/math/blob/d8006a261956b0865cf3e9b3dd3b0da1f9ee19fa/research/collatz-thirty-wrap-exact-high-distance-cell-counts.md), but here a column is an affine center with its entire inventory. The [shared CRT lift](https://github.com/eliottcassidy2000/math/blob/0d051b388c1fe12d23d4bf87ffeccb24913f17c8/research/collatz-literal-strip-bank-crt-product-lift.md) turns the selected center conditions into actual factors.

## Exact replay

```js
const R=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];
const cnt=[[1,1],[3,2],[5,3],[9,2],[2,1],[530,1],[386,4],[36,4],[260,1],[8,1],[520,1],[72,1],[584,3],[144,1],[80,1],[208,2],[48,3],[96,1],[128,1],[768,3]];
const w=new Map([...[3,5,9,386,72,208,48].map(a=>[a,2]),[36,1],[768,1]]);
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(const neg of [false,true]){
 const m=neg?1536*242*2000-373421865-12:373421865;
 const orders=R.map(([a,b,d])=>(a*m+(neg?12*(a-b)-d:d))/b);
 const phase=new Map();
 for(let i=0;i<10;i++)for(let j=1;j<=30;j++){
  const t=j*R[i][0]*242/R[i][1];
  for(let p=j*orders[i];p<Math.min(j*(orders[i]+12),31*m);p++){
   const e=phase.get(p)||[t,0];if(e[0]!==t)throw Error("slope");
   e[1]|=1<<i;phase.set(p,e);
  }
 }
 const groups=new Map(),anchors=new Set(),left=new Map(cnt.map(([a,b])=>[a,24*b]));
 for(const [p,[t,a]] of phase){const h=gcd(p,t),key=(p/h)+"/"+(t/h),inv=groups.get(key)||[];inv.push(a);groups.set(key,inv);if(a===584)anchors.add(key);}
 if(anchors.size!==72)throw Error("anchors");
 for(const key of anchors){for(const a of groups.get(key))if(left.has(a))left.set(a,Math.max(0,left.get(a)-1));groups.delete(key);}
 const demand=[...left].reduce((s,[a,n])=>s+n*(w.get(a)||0),0);
 const charge=[...groups.values()].reduce((s,g)=>s+Math.max(0,g.reduce((v,a)=>v+(w.get(a)||0),0)-2),0);
 let n=0;while([...left.values()].some(Boolean)){
  let best=null,val=0;
  for(const [k,g] of groups){const hit=new Map();for(const a of g)hit.set(a,(hit.get(a)||0)+1);
   const x=[...hit].reduce((s,[a,c])=>s+Math.min(c,left.get(a)||0),0);
   if(x>val){val=x;best=k;}}
  if(!best)throw Error("uncovered");
  for(const a of groups.get(best))if(left.has(a))left.set(a,Math.max(0,left.get(a)-1));
  groups.delete(best);n++;
 }
 if(demand!==870||charge!==177||n!==347)throw Error([demand,charge,n]);
}
```

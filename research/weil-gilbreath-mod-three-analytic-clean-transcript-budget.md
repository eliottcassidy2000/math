# Modulus-three palette: the clean budget for any fault allowance

For the four-bit [guarded palette](https://github.com/eliottcassidy2000/abstract-structures/blob/25beee2bd7192c4f4ef7923f9ebe991102349871/research/gilbreath-four-mask-modulus-first-three-four-read-threshold.md) at fixed modulus 3, with any allowance t≥0 of false residues, the smallest worst **clean** transcript length, over globally correct adaptive protocols, is
```
C(t)=2(t+1)+ceil(3(t+1)/2).
```
This optimizes clean length without imposing a tight worst-case cap. For t≥1 every protocol has worst-case length at least C(t)+t. At t=1 both bounds are simultaneously attained, so **seven clean and eight worst** admit a proof without the earlier full decision-tree search. This differs from the [mod-five two/three-error clean-budget result](https://github.com/eliottcassidy2000/abstract-structures/blob/83fc7fa06a6cfcf9d015145772bc9bad8f71f8b2/research/gilbreath-mod-five-four-mask-adaptive-two-three-fault-budgets.md), which imposes an optimal worst-case cap.

## Lower bound: count on one truthful path, not across the full tree

Follow the truthful transcript of the all-one mask. Use three families of rivals, obtained by changing only one index shore j mod 3; the shore sizes are 2,1,1. Every rival must differ from the answers along this transcript at least r=t+1 times. Otherwise it can imitate the entire adaptive path.

In an allowed row, unguarded zero factors lie on one shore and unguarded factors equal to −1 lie on another. If zero factors are present, only the zero-factor shore can distinguish any anchored rival (changing other shores leaves a zero in place). Within the zero shore an answer differs only when every zero-factor bit there is switched off; the sign part is then fixed. If there are no zero factors, only the sign shore is informative, by a binary parity. This is the [three-shore fixed-bank obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/265714261e8f499f5dabffccaa871c0fdbc2fae9/abstract-concepts/gilbreath-mod-three-zero-reports-do-not-save-reads.md) applied to a single path. A row on the two-bit shore separates at most two of that shore's three rivals, and a singleton shore needs r rows. Therefore the truthful all-one path takes at least C(t).

For the worst-case lower bound, follow the truthful all-one path for C(t)−1 queries. By the same count, some rival differs at most t times, so still survives. The all-one reference has its full allowance of t left. For the next t queries return the rival's exact answer on whichever query the protocol selects; the rival spends no further lies, while the reference can absorb all t queries. Thus both survive at depth C(t)−1+t, and the worst-case depth is at least **C(t)+t**. This is the same delayed-conflict principle as the [binary OR endpoint](https://github.com/eliottcassidy2000/math/blob/a2e5c8d15b4844606408407ec968144c355d3535/research/ramanujan-binary-guarded-mask-adaptive-all-faults.md), but the two-bit shore is charged by three rivals rather than by singletons.

The replay also attains both lower bounds for t=2 and t=3, at (clean,worst)=(11,13) and (14,17). The verified trees have 4,552 and 77,374 possible terminal plays respectively. Simultaneous attainment for arbitrary t≥4 is not shown here.

## Upper bounds

Every individual bit can be read as a sign: use address 4j+1 and guard out the other factors. The two-bit shore consists of j=0,3, so at address 13 the two corresponding factors are 14 and 2, both −1 mod 3. This supplies their XOR as a third sign report. On the two-bit shore, for r=2u repeat each of the three signs u times; for r=2u+1 add two distinct signs. Any pair of masks differs on at least r of these reports, and there are ceil(3r/2) reports. Use r repetitions for each singleton. On any exact clean transcript there is one matching mask and no other mask within t changes, so it is safe to stop after C(t). When no mask matches exactly, an unrestricted fallback can read each bit 2t+1 more times and take its majority.

For one error there is a shorter fallback. Read the three two-bit signs first. A valid binary parity word has no fault, because distinct words are at distance two. If the word is invalid (including a zero residue), the error is spent: two fresh signs and the two singleton signs finish, for at most seven reads. Otherwise query each singleton twice, in order. The first disagreeing pair, if any, spends the error; use one additional clean report of that bit, and query any not-yet-read singleton only once. Thus every clean run takes seven and every run at most eight. A pair of equal invalid residues cannot occur with at most one error.

## Finite clean budgets at other moduli

As a separate exact check, at one fault and optimal worst-case depth, the pair (worst, clean) for moduli 2 through 11 is
```
(9,8) (8,7) (6,5) (5,4) (7,6) (5,3) (5,3) (5,4) (5,4) (4,3).
```
The [earlier worst-depth replay](https://github.com/eliottcassidy2000/math/blob/1977d7e7feb71a3537961a17ca648e51f7ab9417/research/weil-gilbreath-four-mask-adaptive-modulus-budget.md) is extended by a clean counter. If a node still has an unspent rival at the clean limit, it must be fully resolved, not just resolved among unspent rivals. The replay validates every permitted substituted-symbol transcript. The [five-hot seam result](https://github.com/eliottcassidy2000/abstract-structures/blob/64f3cb5ac36b21875da244d94e8f27de872d8916/research/gilbreath-feedback-cooling-and-product-address-thresholds.md) instead tests one syndrome, so this full-mask lower bound does not apply there. Nothing here says which masks actual primes realize.

```js
function audit(q,D,T,C=D){
 const F=65535,rows=[],seen=new Set();
 for(let s=0;s<16;s++)for(let S=0;S<16;S++){
  const P=Array(q).fill(0);
  for(let x=0;x<16;x++){let v=1%q;for(let j=0;j<4;j++)if((x&S)>>j&1)v=v*Math.max(1,s+1-4*j)%q;P[v]|=1<<x;}
  if(!seen.has(P.join())){seen.add(P.join());rows.push(P);}
 }
 const pc=new Uint8Array(F+1);for(let i=1;i<=F;i++)pc[i]=1+pc[i&(i-1)];
 const vol=Array.from({length:D+1},()=>Array(T+1).fill(1));
 for(let d=1;d<=D;d++)for(let t=1;t<=T;t++)vol[d][t]=vol[d-1][t]+(q-1)*vol[d-1][t-1];
 const mem=new Map(), key=(V,d)=>V.join()+","+d;
 const next=(V,U)=>V.map((x,j)=>(x&U)|(j?V[j-1]&~U:0));
 const count=V=>V.reduce((n,x)=>n+pc[x],0);
 function go(V,d){
  if(count(V)<=1)return true;
  if(!d||(V[0]&&D-d>=C))return false;
  let pair=0,n=0,cap=0;
  for(let h=0;h<=T;h++){const c=pc[V[h]];pair+=Math.min(2-n,c)*(T-h);n=Math.min(n+c,2);cap+=c*vol[d][T-h];}
  if(d<=pair||cap>q**d)return false;
  const k=key(V,d);if(mem.has(k))return mem.get(k)!==null;
  for(const P of rows)if(P.every(U=>go(next(V,U),d-1))){mem.set(k,P);return true;}
  mem.set(k,null);return false;
 }
 const initial=[F,...Array(T).fill(0)], possible=go(initial,D);
 let leaves=0;
 if(possible)for(let x=0;x<16;x++){
  function walk(V,d,t){
   if(count(V)<=1){if(V.reduce((a,b)=>a|b,0)!==(1<<x))throw Error("misdecode");leaves++;return;}
   const P=mem.get(key(V,d));if(!P)throw Error("missing query");
   for(const U of P){const cost=+(!(U&(1<<x)));if(cost<=t)walk(next(V,U),d-1,t-cost);}
  }
  walk(initial,D,T);
 }
 return {possible,states:mem.size,leaves};
}
const W=[9,8,6,5,7,5,5,5,5,4], C=[8,7,5,4,6,3,3,4,4,3];
for(let j=0;j<W.length;j++){
 if(audit(j+2,W[j]-1,1).possible
   ||audit(j+2,W[j],1,C[j]-1).possible
   ||!audit(j+2,W[j],1,C[j]).possible)throw Error("budget");
}
for(const [t,c,d] of [[2,11,13],[3,14,17]])
 if(!audit(3,d,t,c).possible)throw Error("higher-fault budget");
```

AI-assisted proof and finite replay.

# Dense four-local budgets on 24 flags without compulsory direct queries

The [distinct systematic theorem](https://github.com/eliottcassidy2000/math/blob/978b8545751c66fac3ebb0e7d8481c21fd362e43/research/gilbreath-four-local-distinct-dense-all-ones-bound.md) gives exact counts at distances 1211–2048 when all 24 direct flags are required. Here the queries are still fixed, distinct, and touch at most four flags, but no direct read is compulsory. The exact query count in the same distance range is
```
1211 ≤ d ≤ 2024:    ceil(25d/4)
2024 ≤ d ≤ 2048:    12950 − floor(25(2048−d)/2).
```
At 1211 this is 7569 rather than 7581, at 2024 it is 12650 rather than 12666, and both coincide at the absolute cap 2048. For every d≤2024 covered here, one can use only triples and quartets. As in the prior work, the finite arithmetic endpoint is unchanged.

## Lower bounds

Write B for the retained check count. For each singleton difference at least d checks must touch its vertex, so the total incidence count is at least 24d. The all-ones difference requires at least d odd-size checks. Each odd-size check uses at most three incidences and the others at most four. Thus 4B≥25d for any bank, with or without distinctness.

For the upper distance band consider the complete bank of all nonempty subsets of sizes 1 through 4, with 12950 checks. Each singleton and the all-ones word has weight 2048. At distance d=2048−r, we can delete at most 24r total incidences and at most r odd-size checks. If L checks are deleted, at most r can be singletons; all others cost at least two incidences. Hence 2L−r≤24r and L≤floor(25r/2).

## Constructions by balanced deletions

**For 0≤r≤24**, remove r singletons and floor(23r/2) pairs, with the degrees balanced jointly. The number removed attains the deletion bound. The number of deleted incidences is at most 24r and the odd count is exactly r. On a support of size h, removal loses at most min(hr,L) replies. For each 2≤h≤23 the complete bank contributes at least 3588, so even deleting every chosen check (at most 300) leaves enough. Singletons and all-ones are controlled by the two deletion budgets.

**For d≤2024**, remove all singles and pairs first. Put t=2024−d, then remove t triples and floor(21t/4) quartets, balancing their incidences jointly. The retained count is 12650−floor(25t/4)=ceil(25d/4). Deletion degree is at most t and the number of deleted odd replies on all ones is exactly t. For a support of size h with complement j=24−h, the deleted odd replies are bounded by
```
min(ht, (j+1)t, t + floor(21t/4)).
```
The first bound counts incidences inside; for the second, any odd quartet also meets the complement oddly and there are at most t removed triples in total. The complete triple-plus-quartet bank gives
```
P(h)=h[C(j,2)+C(j,3)] + (1+j)C(h,3).
```
The stated loss bound gives at least 2024−t at every 2≤h≤23 for each integer 0≤t≤813. This is an exact small integer test, not a random deletion argument. The first failure of this bound is at t=814 on h=12 and 13; it is not a counterexample to the optimal formula there.

Balancing with specified counts in any arities uses the degree-exchange argument of the cited systematic theorem: minimize the degree square sum. If u's degree exceeds v's by at least two, some arity has more selected sets containing u but not v than in the reverse category. One swap from u to v within that arity avoids a collision and strictly decreases the objective. Thus the degrees differ by at most one and the maximum is the ceiling of the average. This treats the cheapest single and pair removals jointly; discarding all direct reads prematurely would miss the top band.

The [atlas distinction between marked incidence and a coarse quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/b358616890e7463ee8015a2740b958c46aaca0ed/abstract-concepts/cycle-syndrome-ordered-candidates.md) applies here too: total incidence controls singleton errors but does not see the all-ones word. It needs a separate odd-arity count. This is fixed readout protection, not an arithmetic ascent estimate.

## Exact integer replay
```js
const a=(()=>{
const C=(n,k)=>k===0?1:n<k?0:C(n-1,k-1)*n/k;
const P=(h,a,b)=>{let s=0;for(let z=a;z<=b;z++)for(let j=1;j<=z;j+=2)s+=C(h,j)*C(24-h,z-j);return s;};
const weight=x=>x?1+weight(x&(x-1)):0;
const complete=Array.from({length:5},()=>[]);
function gen(lo,k,mask=0){if(!k){complete[weight(mask)].push(mask);return;}for(let i=lo;i<=24-k;i++)gen(i+1,k-1,mask|1<<i);}
for(let k=1;k<=4;k++)gen(0,k);
const base=complete.flat().length;
function counts(r){return r<=24?[0,r,Math.floor(23*r/2),0,0]:[0,24,276,r-24,Math.floor(21*(r-24)/4)];}
function check(r){
 const t=r-24,B=counts(r).reduce((a,b)=>a+b,0);
 for(let h=2;h<=23;h++){
  if(t<=0){if(P(h,1,4)-Math.min(r*h,B)<2048-r)return false;}
  else if(P(h,3,4)-Math.min(t*h,(25-h)*t,B-300)<2024-t)return false;
 }
 return true;
}
if(base!==12950||!Array.from({length:838},(_,r)=>check(r)).every(Boolean)||check(838))
 throw Error("range");
for(let q of [1,7,23,24,25,81,200,837]){
 const H=counts(q),gone=new Set(complete.flatMap((rows,k)=>rows.slice(0,H[k]))),d=Array(24).fill(0);
 for(const a of gone)for(let i=0;i<24;i++)d[i]+=a>>i&1;
 for(;;){
  const u=d.indexOf(Math.max(...d)),v=d.indexOf(Math.min(...d));
  if(d[u]-d[v]<=1)break;
  const sw=(1<<u)^(1<<v), key=[...gone].find(z=>(z>>u&1)&&!(z>>v&1)&&!gone.has(z^sw));
  if(!key)throw Error("swap");
  gone.delete(key);gone.add(key^sw);d[u]--;d[v]++;
 }
 const hist=Array(5).fill(0);for(let z of gone)hist[weight(z)]++;
 if(hist.join()!==H.join()||Math.max(...d)!==q)throw Error("degree");
}
return [base,base-counts(837).reduce((a,b)=>a+b)];
})();
if(a.join()!=="12950,7569")throw Error("counts");
console.log(a);
```

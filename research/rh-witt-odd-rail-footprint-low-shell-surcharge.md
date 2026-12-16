# Exact small surcharges for the odd-precision Witt rail footprint

The [closed-form rail count](https://github.com/eliottcassidy2000/math/blob/276c1f1b7cc346bc22532cf58ba99aeac6c10a2e/research/rh-witt-rail-count-closed-form-and-direct-coloring.md) and [leading cost](https://github.com/eliottcassidy2000/math/blob/748bece5ed2846b90341fb9da1e3388b85b34192/research/rh-witt-independent-rail-length-sharp-leading-budget.md) price distinct physical return rails. We give an exact O(k)-size test for whether the high-clique length bound is attained at odd precision, and price every surcharge up to one high-tap spacing. There are examples where the highest low valuation shell passes the test but a lower shell forces an extra cost. This is not the [square-precision exact formula](https://github.com/eliottcassidy2000/math/blob/4d795b6be396eb5f4119077b1fd54fe89b2c99a3/research/rh-witt-mod-prime-square-exact-rail-footprint.md), and no global RH bound is asserted.

Use odd precision k=2a+1 and the usual conflict rule: distinct degrees i,j conflict iff i+j≤D and min(k,v_p(i))+min(k,v_p(j))>k. Put M=p^(a+1), q=floor((D+M)/(2M))≥2, N=M floor(D/M), and V=p floor(D/p). High taps are multiples of M; low taps have valuations 1 through a. Let B be the minimum sum of rail maxima. The baseline is
```
B0 = V + M q(q−1)/2 .
```

## Named-shell criterion

For each low shell t=1,…,a define
```
P_t = p^(a+1−t)
H_t = M P_t ceil(q/P_t)
ell_t = last positive degree of exact valuation t at or below D−H_t (or zero)
S_t = M · last j<q not divisible by P_t.
```
This takes only division and one possible decrement per shell. Then **B=B0 iff ell_t≤S_t for every t**.

Here is the necessity, which is the useful additional mark. On high taps alone, the initial q-clique and the last high N give the bound N+M q(q−1)/2. Equality forces the class containing N to contain qM rather than another clique member. All other maxima must be exactly M,2M,…,(q−1)M. Therefore that longest high rail contains every high degree ≥qM. The correction V−N is also forced if V exceeds N: any rail containing V adds at least this much to its high-only maximum. At equality V must belong to the longest rail and there can be no other extra cost or low-only rail. A low tap of valuation t first conflicts with a high multiple of M P_t, so the first conflicting choice on the long rail is exactly H_t. All low taps in that shell through ell_t must sit elsewhere. Since their degree plus H_t is at most D, their degree plus any singleton high jM with j<q is also at most D. So their singleton eligibility is exactly p-adic: j is allowed iff P_t does not divide j. The largest available size is S_t, and it can take the entire shell. All lows are independent. This proves both the criterion and a direct assignment.

## Exact surcharge up to M

Preserve the high-only minimizing arrangement and put the largest tap V on the longest rail. Let j₀=q−1. When p does not divide j₀, this singleton accepts every forced low shell; the minimum extra cost is
```
E = max(0, max_t ell_t − j₀M).
```
When p divides j₀, put j₁=q−2, a unit. Let A be the largest ell_t whose shell is **ineligible** at j₀, and C the largest ell_t whose shell is eligible at j₀; use zero for an empty maximum. Then the best cost on these high rails is
```
E = min(
  max(0,A−j₁M) + max(0,C−j₀M),
  max(0,max(A,C)−j₁M)
).
```
Ineligible shells go to j₁. For the optional shells the optimum either puts them on j₀ or pools them all on j₁. For the lower bound, distinguish whether the largest optional tap is assigned to j₀ or to an earlier singleton; there is no larger earlier singleton than j₁. Smaller singleton rails cannot lower that cost. Empty shell banks give E=0.

The exact statement with all colorings allowed is
```
min(B−B0,M) = min(E,M).
```
Any nonminimal high-only arrangement costs at least one full M extra, because high maxima are M-multiples. With high-only equality, putting V off the longest rail costs at least N−(q−1)M≥M more than the baseline correction. A low-only rail with degree ≥M also costs a full M; a low-only rail with smaller maximum can be moved to the always-compatible singleton M, without changing its cost. Thus any surplus smaller than M is achieved with the arrangement and the two-slot optimization above. The direct assignments always use exactly q rails.

## Exact family where the lowest active shell matters

Let p≥3, a≥2, q=p²−1, and D=2qM+p^(a−1). At t=a, the allowed cap is (q−1)M, and the last forced low tap of valuation a is below it. Nevertheless the t=a−1 shell contains exactly the boundary degree d=(q−1)M+p^(a−1), above the cap. It meets the high tap (q+1)M=p²M precisely at cutoff D, and their valuations pass the test. The anchor (q−1)M accepts every low shell (its index is a p-unit), and enlarging it to d suffices. The exact surcharge is therefore p^(a−1). For p=3, k=5 and D=435, the baseline is 1191 and the true cost is 1194: the missed low tap is 192, and it conflicts with 243 on the long rail.

This isolates the same distinction between keeping or forgetting a *named* shell that appears in the [Collatz Pell lift](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) and the [Paley nine-clock](https://github.com/eliottcassidy2000/math/blob/ed52d09dda0173cf8eaaaac55fa9af4b2746c6dd/research/paley-nine-mixed-excursion-exact-partner-return.md). The [crown bank’s mixed-conflict obstruction](https://github.com/eliottcassidy2000/math/blob/9458aa4bab40418d098a4f7c77747568b119f0f5/research/gilbreath-thirteen-wheel-166-bank-mixed-exchange-barriers.md) is another reminder that two clean assignments need not fit together. Here the valuation shell supplies an exact assignment and obstruction, not just an analogy.

## Replay (Node.js)

```js
const A=require('node:assert/strict');
function vk(n,p){let t=0;while(n%p===0){t++;n/=p;}return t;}
function exact(p,k,D){
 const J=Array.from({length:Math.floor(D/p)},(_,i)=>p*(i+1)),n=J.length,N=1<<n;
 const best=Array(N).fill(Infinity), ok=new Uint8Array(N), max=new Uint16Array(N);
 best[0]=0;ok[0]=1;
 const adj=J.map((a,i)=>J.reduce((bits,b,j)=>bits|((i!==j&&a+b<=D&&Math.min(k,vk(a,p))+Math.min(k,vk(b,p))>k?1:0)<<j),0));
 for(let mask=1;mask<N;mask++){
  const i=31-Math.clz32(mask&-mask), r=mask&(mask-1);
  ok[mask]=ok[r]&&!(adj[i]&r);max[mask]=J[31-Math.clz32(mask)];
  for(let sub=r;;sub=(sub-1)&r){
   const block=sub|(mask&-mask);
   if(ok[block])best[mask]=Math.min(best[mask],max[block]+best[mask^block]);
   if(!sub)break;
  }
 }
 return best[N-1];
}
function data(p,k,D) {
 const a=(k-1)/2,M=p**(a+1),q=Math.floor((D+M)/(2*M)),N=M*Math.floor(D/M),V=p*Math.floor(D/p);
 if(q<2)return null;
 let ok=true,rows=[];
 for(let t=1;t<=a;t++){
   const B=p**(a+1-t),H=M*B*Math.ceil(q/B),T=D-H;
   let j=q-1;if(j%B===0)j--;
   const S=M*j;
   let z=Math.floor(T/p**t);if(z>0&&z%p===0)z--;
   const ell=Math.max(0,z)*p**t;
   rows.push([t,H,ell,S]);if(ell>S)ok=false;
 }
 return {base:V+M*q*(q-1)/2,ok,rows};
}
let checks=0;
for(const p of [2,3,5,7])for(const k of [1,3,5,7])for(let D=0;D<=13*p;D++){
 const z=data(p,k,D);if(!z)continue;A.equal(exact(p,k,D)===z.base,z.ok);checks++;
}
for(const p of [3,5,7,11])for(const a of [2,3,4]){
 const M=p**(a+1),q=p*p-1,D=2*q*M+p**(a-1);
 const z=data(p,2*a+1,D);A.equal(z.ok,false);
 A.equal(Math.max(...z.rows.map(([t,H,ell,S])=>ell-(q-1)*M)),p**(a-1));
}
console.log({exhaustive:checks,example:data(3,5,435)});
```
The partition DP independently optimizes the full small graph and tests the zero-surcharge criterion on 205 banks, plus the named shell threshold on twelve examples of the infinite family.

# Exact sunflower read costs with directional errors and erased reports

Extend [Weil's symmetric mixed-fault theorem](https://github.com/eliottcassidy2000/math/commit/600765b3a7491185886aa96c5985c798fe52f59f). The baseline is all zero; each of m rivals has s common ones and a private disjoint petal of ones. Distinguish baseline from the set of rivals, with no physical coordinate read twice. Let f be the allowed false positives, g the allowed false negatives, and e the number of located missing reports. Directions here are in this normalized observer, not silently translated to unnormalized physical flags.

Put L=f+g+e+1 and b=max(0,L−s). If any petal has size <b, no reader works. Otherwise the exact costs are **L+(m−1)b fixed**, and **L+(m−1)min(g+1,b) adaptive**. Only the false-negative budget determines the private-petal stopping price. Three disjoint petals and one missing report give 11 adaptive reads for (f,g)=(4,1), but 17 for (1,4); both require 21 fixed reads.

**Fixed.** A baseline–rival difference support must be met at least L times: at lesser distance, the adversary can distribute the differences among e erasures, f reported ones and g reported zeroes. Read min(s,L) common flags and b from every petal. This also gives feasibility on the full menu.

**Adaptive upper bound.** Keep the fixed option. If s<L, first read all shared flags unless decided. After u ones, z zeros and k shared erasures, the baseline has h=f−u false positives left. Each rival has j=g−z false negatives left. Process the first m−1 petals in order, skipping excluded rivals. At most j+1 zeros are needed in each. If the baseline survives I private ones before the last petal, at most h−I+j+1 nonmissing answers there finish the last comparison. Each petal's capacity is sufficient since h+j+1 plus e−k equals L−s. A branch excluding the baseline earlier uses at most h+1 private ones and m(j+1)−1 private zeros before stopping; otherwise the same bound follows by adding the last-petal budget. Altogether the cost is at most s+h+m(j+1)+(e−k), bounded by L+(m−1)(g+1).

**Adaptive lower bound.** Erase the first e shared queries, give ones on the next f shared queries, and give zeros on petals. Continue until both shared quotas are reached or m−1 rivals have been excluded. In the first case, continue with zeros: each rival needs L queries in its difference support before the baseline can be declared. This costs the fixed bound. In the second case no common zero has occurred. The m−1 eliminated rivals each required g+1 disjoint private zeros. On the last rival's remaining difference flags, finish the unspent erasure quota, then the one quota, then answer zero. The baseline and last rival coexist until that difference support has been read L times, disjointly from the earlier (m−1)(g+1) reads. This gives the second bound. For s>=L or m=1 the same two-word separation argument suffices. For t total arbitrary wrong replies take f=g=t in the upper bound. The lower-bound transcripts just described use only false positives on the baseline and only false negatives on each still-viable rival, so are legal even for the symmetric total budget.

The [four-class mixed-flag frontier](https://github.com/eliottcassidy2000/math/commit/665576110c0afdb183f50e2073a28238431c183c) at 562 has a two-rival conflict sunflower with s=4 and a petal of size two. At t=2 the three answers for e=0,1,2 are 6,8,infeasible. This theorem concerns a finite observer, not prime occurrence.

Adjacent atlas: [missing flags are not lost buckets](https://github.com/eliottcassidy2000/abstract-structures/commit/b5f92effd15060f2c68f728610a6b6224f9e27aa), [last-claimed-pair feedback](https://github.com/eliottcassidy2000/abstract-structures/commit/28953134fb10b8cbf63b163f4efd536dbed045f0). Lateral draws: [physical Golay winding support](https://github.com/eliottcassidy2000/math/commit/0261a7a9663855ec067d25aa6d6355fec3ed5a56), [signed Moore residual before a norm](https://github.com/eliottcassidy2000/math/commit/a660dff53f81390941318acf5c545403d1529862), [bounded deck-packing positive faces](https://github.com/eliottcassidy2000/math/commit/06fe4482a3b66af2286dcfbce9a5352d72c50f84).

```js
function optimal(s,P,f,g,e){
 const L=f+g+e+1;if(P.some(p=>s+p<L))return Infinity;
 const A=[s,...P],B=P.map(()=>[f,g]);B.unshift([f,g]);const memo=new Map();
 function solve(A,B,e){
  if(!B[0]||B.slice(1).every(b=>!b))return 0;
  let k=A.join()+"/"+B.map(b=>b?b.join(":"):"-").join()+"/"+e;if(memo.has(k))return memo.get(k);
  let best=Infinity;
  for(let i=0;i<A.length;i++)if(A[i]){
   const C=A.slice();C[i]--;
   function report(v){return solve(C,B.map((b,j)=>{if(!b)return null;const expected=+(j>0&&(i===0||j===i));if(expected===v)return b;
    const q=v===1?0:1;if(!b[q])return null;const c=b.slice();c[q]--;return c;
   }),e);}
   best=Math.min(best,1+Math.max(report(0),report(1),e?solve(C,B,e-1):0));
  }
  memo.set(k,best);return best;
 }
 return solve(A,B,e);
}
let checked=0;
for(let m=1;m<=3;m++)for(let f=0;f<=1;f++)for(let g=0;g<=1;g++)for(let e=0;e<=1;e++){
 const L=f+g+e+1;
 for(let s=0;s<=L+1;s++){
  const a=[],q=Math.max(0,L-s);
  function go(){if(a.length===m){
   let ex=a.every(p=>p>=q)?L+(m-1)*Math.min(g+1,q):Infinity;
   if(optimal(s,a,f,g,e)!==ex)throw Error(JSON.stringify([s,a,f,g,e,ex]));checked++;return;
  }for(let p=Math.max(0,q-1);p<=q+1;p++){a.push(p);go();a.pop();}}
  go();
 }
}
if(checked!==1004)throw Error(checked);
```

# Sunflower flags: exact asymmetric errors and located erasures

**Proved.** Suppose a center word is all zeros on the distinguishing coordinates. Each of m≥1 rival words has ones on the same s core coordinates and on its own petal; the petals are disjoint. Distinguish the center from the union of rivals, not one rival from another. Allow at most a false ones (0→1), b false zeros (1→0) and e located erasures. No physical bit may be read twice. Write L=a+b+e+1 and d=max(0,L−s). A solution exists iff every petal has at least d positions; the exact budgets are

```
fixed     = L + (m−1)d
adaptive  = L + (m−1)min(b+1,d).
```

This extends the [exact symmetric sunflower](https://github.com/eliottcassidy2000/math/blob/0f6841ffb470bff853636ee1ef54ba03bbcde063/research/weil-centered-sunflower-lie-game-exact-read-cost.md) and the [symmetric located-erasure theorem](https://github.com/eliottcassidy2000/math/blob/600765b3a7491185886aa96c5985c798fe52f59f/research/weil-centered-sunflower-false-flags-and-located-erasures.md). The orientation matters: with three rivals, one core position and one erasure, two false ones cost six adaptive reads; two false zeros cost ten. Both fixed costs are ten. The all-zero orientation is a hypothesis, not a coordinate normalization one may silently apply to a directional channel with mixed physical polarities.

## Fixed budget and feasibility

On a center/rival difference set, a common report can use up to a ones, b zeros and e located erasures: the ones are errors only against the center and the zeros only against that rival. Thus every fixed menu must hit each difference set at least L times. If a full difference set is too small, even adaptation is impossible, because offering all named reports leaves an ambiguous transcript. Otherwise read as much of the core as useful, then fill separately from the petals. The minimum is L+(m−1)d.

## Adaptive upper bound

Besides using the fixed menu, first query the core, then process the petals in order until each rival has b+1 zero reports on its distinguishing coordinates. If a+1 ones arrive anywhere, output rival; if each rival has b+1 such zeros, output center. An entire core plus one petal cannot be exhausted without one of these conditions on that pair: otherwise there would be at most a+b+e reports. If z zeros were read on the core, they count toward every rival's b+1, so there are at most m(b+1) zeros overall. When ending on the (a+1)st one, at least one of those zero targets is still unfilled, so there are at most m(b+1)−1 zeros. In either case, with at most e erasures, the total is at most a+e+m(b+1)=L+(m−1)(b+1).

## Matching adversary

It suffices to consider s<L. Answer the first e core reads with located erasures, the next a core reads with ones, and all private reads with zeros. Continue until both core fault budgets have been spent or m−1 rivals have been excluded. The center is always compatible.

* If both budgets are spent first, answer zero thereafter. Every rival has to accumulate b+1 zeros in its difference set. All e erasures and a ones already lie in every difference set, hence every rival needs L hits. This costs at least the fixed bound.
* Otherwise no core zero has been read, so the first m−1 exclusions already cost (m−1)(b+1) separate private hits. For the remaining rival, put the outstanding erasures and false ones on subsequent reads of its difference set, then answer zero there. Elsewhere answer zero. The center and this rival remain compatible until their difference set has L hits. None of the previously counted private hits is in it. This costs at least L+(m−1)(b+1).

Taking the smaller branch proves the exact formula. For m=1 just apply the single-pair hit bound. This is a finite observer theorem; it does not grant any additional CRT completions or prove a prime-endpoint result.

## Exact check on unequal petal sizes

```js
function exact(s,P,a,b,e){
 const M=P.length, memo=new Map();
 function go(A,U,V,E){
  if(U[0]<0||V[0]<0||U.slice(1).every((v,j)=>v<0||V[j+1]<0))return 0;
  const k=[A,U,V,E].join('/');if(memo.has(k))return memo.get(k);
  let r=Infinity;
  for(let i=0;i<A.length;i++)if(A[i]){
   const B=A.slice();B[i]--;
   const ones=j=>j>0&&(i===0||i===j);
   const ans1=go(B,U.map((v,j)=>Math.max(-1,v-Number(!ones(j)))),V,E);
   const ans0=go(B,U,V.map((v,j)=>Math.max(-1,v-Number(ones(j)))),E);
   const er=E?go(B,U,V,E-1):0;
   r=Math.min(r,1+Math.max(ans1,ans0,er));
  }
  memo.set(k,r);return r;
 }
 return go([s,...P],Array(M+1).fill(a),Array(M+1).fill(b),e);
}
let cases=0;
for(let m=1;m<=3;m++)for(let a=0;a<=1;a++)for(let b=0;b<=1;b++)for(let e=0;e<=1;e++){
 const L=a+b+e+1;
 for(let s=0;s<=L+1;s++){
  const d=Math.max(0,L-s), X=L+(m-1)*Math.min(b+1,d);
  const P=Array(m).fill(d);
  for(let j=0;j<m;j++)P[j]+=j%2;
  if(exact(s,P,a,b,e)!==X)throw Error([s,P,a,b,e,X]);
  cases++;
  if(d>0){P[0]--;if(exact(s,P,a,b,e)!==Infinity)throw Error("infeasible");cases++;}
 }
}
if(cases!==168)throw Error(cases);

```

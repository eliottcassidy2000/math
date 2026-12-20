# Span 12 is globally sharp for a silent parity error

The [two-window eight-attempt strategy](https://github.com/eliottcassidy2000/math/blob/96f7a8c26a112103e1270853bac4e7b94e2d20d4/research/gilbreath-pascal-rise-clock-one-lie-distinct-local-feedback.md) costs at most 12 in total span on the marked 12-coordinate rise-clock fixture. This is globally sharp even allowing all 78 contiguous intervals (including crossing intervals) and arbitrarily many distinct attempts. By contrast, a seven-attempt strategy capped at interval length four must pay **at least 13**, although that count is feasible with a larger span by the [seven-attempt locality replay](https://github.com/eliottcassidy2000/math/blob/0202516b97c1a02aa02c6c3c98a81a52c510cd4b/research/euler-pascal-rise-clock-one-lie-adaptive-locality.md).

Use the same four-resource minimax state as in the locality proof, with one extra budget: a query now consumes one attempt and its full length in span. Under maximum total span 11 the total attempt cap 11 is redundant. The solver rejects this budget even with maximum single interval length 12. Under seven attempts and maximum length four it rejects total span 12. For reproducibility, define E and rows as in the [fixed-distance census](https://github.com/eliottcassidy2000/math/blob/2ab29681c2a6723d45fd8b2b1cce6182d43a3da2/research/gilbreath-pascal-rise-clock-one-error-minimum-eight-probes.md) and run:

```js
const F=(1n<<299n)-1n;
const hits=E.map((_,i)=>rows.reduce((s,r,j)=>s|((r>>BigInt(i)&1n)<<BigInt(j)),0n));
function solve(L,span,cap){
 const T=E.map((q,i)=>({...q,h:hits[i],u:1n<<BigInt(i)})).filter(q=>q.w<=L),memo=new Set;
 function f(B,C,a,U,w,b){
  if(!B&&!C)return true;
  if(Math.min(w,b)<=a+(B?1:0))return false;
  const k=[B,C,a,U,w,b].join();if(memo.has(k))return false;
  let Q=T.filter(q=>!(q.u&U)&&q.w<=w&&(q.h&(B|C)));
  if(!a&&!B){
   let best=null;
   for(let j=0;j<299;j++)if(C>>BigInt(j)&1n){
    const z=Q.filter(q=>q.h>>BigInt(j)&1n);
    if(!best||best.length>z.length)best=z;
    if(best.length<=1)break;
   }
   Q=best??[];
  }
  for(const {h,u,w:c} of Q){
   const V=U|u;
   if(!f(B&~h,(C&~h)|(B&h),a,V,w-c,b-1))continue;
   if(a&&!f(B&h,(C&h)|(B&~h),0,V,w-c,b-1))continue;
   return true;
  }
  memo.add(k);return false;
 }
 return [f(F,0n,1,0n,span,cap),memo.size];
}
if(String(solve(12,11,11))!=="false,180204" ||
   String(solve(4,12,7))!=="false,69707")throw Error("span frontier");
```
B,C record bad alternatives with zero and one lie spent, a is the reference's lie allowance, and U preserves physical distinctness. If a query distinguishes no remaining bad alternative, the adversary can answer the reference value with no new information, so such a query is never needed in a winning policy. When all surviving candidates have spent their lies, fixed hitting sets can be reordered to address any selected witness first. This verifies a geometric/readout bound on the finite parity word, not a new statement about prime adjacency.

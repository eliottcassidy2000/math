# Exact adaptive erasure cost when Lucas windows reduce to intervals

On a dyadic carrier of N=2^m sites, a query reads the indexed positions in a cyclic translate of the binary submasks of depth d. The physical start may not be reused, and up to f queries can be flagged erased. There are no wrong values. Write s for the number of positions in one window and q=N/s. Assume f<s, otherwise even the full bank can lose one site.

Let H=2^h be the alias count of one support, where h is the leading run of 1s in the m-bit depth. After removing those high bits, suppose the nonzero lower bits are **one contiguous run**, possibly the empty run. For a nonempty run beginning at bit a, let c=2^a. The exact adaptive budget is
```
q + f + min(c, floor(f/H)).
```
For an empty lower mask take c=1: then s=H, so the surcharge is zero. This extends the [first stabilizer threshold](https://github.com/eliottcassidy2000/math/blob/fbd4a4132963a1edd7f2364aaa0589709060d531/research/gilbreath-cyclic-lucas-erasures-at-the-window-stabilizer-threshold.md) to **all** erasure counts in this interval family. It prices indexed Lucas reads, not full arbitrary jets or the Gilbreath wall.

## Quotient geometry

Removing the leading run takes the support to a smaller circle and leaves H physical aliases per quotient start. The trailing zero run splits that circle into c residue classes. In each class one query reads a cyclic interval of length k=s/H, and the class length L is a multiple of k. No query touches two classes. The clean budget of a class is q₀=L/k=q/c.

## Greedy upper bound in one class

Start with any successful interval as the anchor. Unwrap the class at this interval's left endpoint. Subsequently let x be the first uncovered site in that direction and try the start at x, then x−1, x−2, and so on until one succeeds. At each candidate start try only unused physical aliases, moving on after all H have erased. The interval beginning at the successful start x−ℓ advances the frontier by k−ℓ, instead of k. It charges the loss ℓ to the H erasures at each of the ℓ skipped starts; earlier erasures of these aliases also count. A previously successful interval cannot have covered the current first uncovered site.

The charged ranges are disjoint. For the first step after the anchor, the k−1 starts strictly between the anchor and x, together with x, cannot all be exhausted because f_i<Hk in this class. After choosing x−ℓ, the next frontier is x+k−ℓ. The k−ℓ candidate starts strictly above x cannot all be exhausted: that would require H(k−ℓ) erasures disjoint from the Hℓ just charged, again Hk in total. Hence the next successful start lies strictly above x. Until termination all these ranges stay within one unwrapped circle. The cumulative loss is at most floor(f_i/H)<k, so q₀ clean reads suffice if f_i<H, and q₀+1 clean reads suffice otherwise. Add the actual erasures themselves. The algorithm does not need to know f_i ahead of time.

## Matching lower bound

For any class with f_i<H one needs at least q₀+f_i queries, by returning f_i initial erasures. For f_i≥H the stabilizer adversary adds one clean query: first erase f_i−H, then allow q₀−1 clean windows. A policy with room for only one further clean window must now cover precisely the entire residual interval of size k in one query (or is already impossible). Erase each eligible physical alias of that exact window, at most H; then a partial clean window is insufficient, and any remaining erasure budget can be spent before another success. The adversaries run separately on the disjoint classes, even if queries are interleaved. Allocate at least H erasures to min(c,floor(f/H)) classes and distribute the rest, always with f_i≤f<s. This attains the lower bound. Conversely at most that many classes can incur a surcharge in the greedy upper bound.

For example at depth 6 on sixteen sites, the two stride-two interval classes have H=1, and the budgets for f=0,1,2,3 are 4,6,8,9. For depth 13, H=4 and a single interval class gives budgets 2,3,4,5,7,8,9,10. The interval hypothesis matters: depth 5 on sixteen sites has two separated lower 1-bits and only one class, but its exact sequence is 4,6,7,9, not 4,6,7,8.

## Exact finite replay

This minimax allows all sequences of choices, not just greedy. The state tracks covered sites, consumed physical starts, remaining erasures and queries. Answer contents cannot improve the all-zero lower bound, while a nonerased query always reveals its full support. Both the successful and erased children must win. The check exhausts the interval cases at carrier 8 and 16 and also checks the scope counterexample.

```js

function erasures(N,d){
 const A=Array.from({length:N},(_,i)=>i).filter(i=>(i&d)===i),s=A.length,q=N/s,U=(1<<N)-1;
 const masks=Array.from({length:N},(_,j)=>A.reduce((m,i)=>m|1<<((i+j)%N),0));
 const through=Array.from({length:N},(_,i)=>masks.reduce((m,b,j)=>m|(b&(1<<i)?1<<j:0),0));
 const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
 const memo=new Map,base=2**N;
 function can(covered,used,f,k){
  if(covered===U)return true;
  if(k<f+Math.ceil(pop(U^covered)/s))return false;
  for(let c=U^covered;c;c&=c-1)if(pop(through[31-Math.clz32(c&-c)]&~used)<=f)return false;
  const key=covered+base*(used+base*(f+(N+1)*k));if(memo.has(key))return memo.get(key);
  const order=[];for(let j=0;j<N;j++)if(!(used>>j&1)&&((masks[j]&~covered)!==0))order.push(j);
  order.sort((a,b)=>pop(masks[b]&~covered)-pop(masks[a]&~covered));
  const ok=order.some(j=>can(covered|masks[j],used|1<<j,f,k-1)&&(!f||can(covered,used|1<<j,f-1,k-1)));
  memo.set(key,ok);return ok;
 }
 const w=[];for(let f=0;f<s;f++){let k=q+f;while(!can(0,0,f,k))k++;w.push(k); }
 return {N,d,s,q,H:masks.filter(m=>m===masks[0]).length,w};
}

let checked=0;
for(const N of [8,16])for(let d=0;d<N-1;d++){
 const {w,H,q}=erasures(N,d);
 let m=Math.log2(N);while(m&&(d&1<<(m-1)))m--;
 const z=d&((1<<m)-1),a=z?31-Math.clz32(z&-z):0,u=z>>a;
 if(u&(u+1))continue;
 for(let f=0;f<w.length;f++){
  if(w[f]!==q+f+Math.min(1<<a,Math.floor(f/H)))throw Error([N,d,f,w[f]]);
  checked++;
 }
}
const W=erasures(16,5).w;
if(W.join()!=="4,6,7,9")throw Error("scope counterexample");
console.log(checked,W);

```

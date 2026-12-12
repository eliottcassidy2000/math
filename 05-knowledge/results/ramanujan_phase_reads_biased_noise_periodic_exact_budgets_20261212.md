# Biased phase noise breaks the universal digit-reversed schedule

[Fermat's digit reversal](https://github.com/eliottcassidy2000/math/commit/dce457db03b82e26e967a42356786c59a203a431) is optimal at every budget against a uniform random phase. The uniform null is essential. Under an iid nonuniform symbol law, **no single nested fixed schedule is optimal at all budgets** already for order two on 16 binary slots. In that example there is also a strict adaptive improvement at the first budget where digit reversal loses.

The detector must accept every genuine codeword, and the null reports are independent with a specified common distribution π. It queries s distinct slots. This is a biased ambient-word null, not adaptive decoding of flips relative to an unknown nonzero phase.

## Exact fixed masks at every prime-power order

Take N=p^m slots over a field of characteristic p and order k=p^j≤N. In the repeated-root code language of [Castagnoli–Massey–Schoeller–von Seemann](https://www.isiweb.ee.ethz.ch/papers/arch/gcasta-mass-inspec-1991-1.pdf), the single-root identity (S−1)^k=S^k−1 holds by Frobenius. Therefore valid phases are exactly the words constant on each of the k residue classes modulo k, with B=N/k slots per class.

If a class has t queried slots, its null acceptance factor is f(t)=Σ_x π_x^t for t≥1, and f(0)=1 since an untouched class contributes no constraint. Class factors multiply. For a nontrivial law (at least two symbols of positive mass), let l=ceil(s/B) and write s=la+b, 0≤b<l. The exact optimal fixed acceptance probability is

    f(a)^(l−b) f(a+1)^b.

For s=0 the optimum is one. Every optimum uses exactly l classes. If the positive probabilities are not all equal, their occupied counts must be as balanced as possible; if the law is uniform on its support, every allocation over l occupied classes ties.

Indeed, for fixed occupied count, log f(t) is convex by Cauchy–Schwarz, giving balanced counts and strictness when positive π's differ. To compare occupied counts, write f(t)=π_max^t g(t); then g(t)>1 is nonincreasing for every positive t. When the number of classes increases from l to l+1 the sorted balanced widths in the first l positions cannot increase (their floor decreases, or stays fixed while there are fewer ceiling widths). Thus each of the corresponding g factors cannot decrease and the extra factor is greater than one. The factor π_max^s is common. A point-mass null, excluded above, is always accepted.

Digit reversal fills a residue class before the next. With k≥2 and B≥3, at budget B a law with unequal positive probabilities forces every sample into one class, but at B+1 it needs two balanced classes. No nested fixed schedule can do both. Uniform ambient acceptance only prices the number of classes, which is why the rank-optimal schedule remains correct there.

## Exact adaptive answer for two residue classes

This part applies to binary order two or any abstract two-class equality code, with arbitrary π and B slots in each class.

* For s≤B the optimal acceptance is f(s): the transcript with every report equal to x must be accepted for every x, since it extends to a valid constant word; concentrating in one class attains this lower bound.
* For B<s≤2B the optimal acceptance is

       Σ_(x,y) min(π_x,π_y)^B max(π_x,π_y)^(s−B).

  Read one slot from each class first. On a compatible branch, spend the remaining samples on the rarer observed class until its capacity is exhausted, then on the other.

To prove the second assertion, consider any deterministic strategy and condition on the first observed symbol x. Along the surviving branch, every further report in that class must equal x. Thus the number a of probes there before opening the other class is determined by x alone. Once the second class opens with value y, all further compatible outcomes in either class are determined; the strategy can only decide how to distribute the remaining counts. For a final first-class count i, the acceptance contribution of that branch is π_x^i π_y^(s−i), and the available interval for i is [max(a,s−B),B]. Opening immediately makes that interval as large as possible for every (x,y). Minimize at the endpoint spending B on the rarer letter. Rejected branches can be filled out arbitrarily to the exact budget. Randomization cannot improve a minimum over deterministic policies. For a law with unequal positive probabilities and B<s<2B this beats every fixed mask strictly: no fixed split puts B probes on the rarer side in both orderings of unequal values.

For N=16,k=2,s=9 and π=(1/4,3/4), digit reversal accepts 26,248 / 262,144 of the null, the best fixed split (4,5) accepts 20,008 / 262,144, and the adaptive split accepts **19,690 / 262,144**. This compares the exact same zero-false-rejection requirement at each budget.

## Archive and replay

The [second Robba-digit session](https://github.com/eliottcassidy2000/math/commit/0dcc45f26c0e214e7324381cee06e3da82c9dd0a) shows how two substitutions can agree on a first invariant and differ at the next. The transfer here is the need to retain more than rank: repeated symbols in a class carry powers of their individual probabilities. The physical phase decoder and exact masks are finite algebra; this says nothing about the bias of actual prime gaps or the Gilbreath conjecture. Adaptive optimality beyond two classes, or non-prime-power difference orders, is not asserted.

Exact replay compares 29,820 fixed occupancy profiles in 3,360 settings, then verifies the adaptive formula against a direct dynamic program in 420 settings (74,088 memoized states). Integer weights are proportional to probabilities, so every strategy in a fixed budget has the same denominator.

```js
function weight(f,t){return t?f.reduce((a,b)=>a+BigInt(b)**BigInt(t),0n):1n}
function fixed(W,B,k,s){
 let best=null,who=[],profiles=0;
 function walk(L,z,hi,prod){
  if(!L){if(z)return;profiles++;if(best===null||prod<best){best=prod;who=[L]}return}
  for(let t=Math.max(0,z-(L-1)*hi);t<=Math.min(hi,z);t++)walk(L-1,z-t,t,prod*weight(W,t))
 }
 walk(k,s,B,1n);
 const l=Math.ceil(s/B);
 const a=l?Math.floor(s/l):0, b=l?s-l*a:0;
 const pred=weight(W,a)**BigInt(l-b)*weight(W,a+1)**BigInt(b);
 if(best!==pred)throw Error("fixed optimum");
 return profiles;
}
function adaptive(W,B,s){
 const cache=new Map();
 function F(x,y,r,i,j){
  if(!r)return 1n;
  const key=[x,y,r,i,j].join();if(cache.has(key))return cache.get(key);
  let m=null;
  function use(a,v){
   if(!a)return;
   const z=v<0?W.reduce((t,w,e)=>t+BigInt(w)*a(e),0n):BigInt(W[v])*a(v);
   if(m===null||z<m)m=z;
  }
  use(i<B?(v=>F(v,y,r-1,i+1,j)):null,x);
  use(j<B?(v=>F(x,v,r-1,i,j+1)):null,y);
  cache.set(key,m);return m;
 }
 const a=F(-1,-1,s,0,0);
 const pred=s<=B?weight(W,s):W.reduce((z,v)=>z+W.reduce((x,w)=>x+BigInt(Math.min(v,w))**BigInt(B)*BigInt(Math.max(v,w))**BigInt(s-B),0n),0n);
 if(a!==pred)throw Error("adaptive optimum");
 return cache.size;
}
function replay(){
 let masks=0,banks=0,policies=0,states=0;
 for(const W of [[1,3],[1,1],[1,2,4],[2,2,3],[0,2,2,5],[1,3,3,7]]){
  for(let B=2;B<=8;B++){
   for(let k=1;k<=5;k++)for(let s=0;s<=B*k;s++){masks+=fixed(W,B,k,s);banks++}
   for(let s=1;s<=2*B;s++){states+=adaptive(W,B,s);policies++}
  }
 }
 const W=[1,3],a=(i,j)=>weight(W,i)*weight(W,j);
 return {masks,banks,policies,states,digit:String(a(8,1)),fixed:String(a(5,4)),adaptive:String(weight(W,9)+2n*3n),den:String(4n**9n)};
}
console.log(replay());
```

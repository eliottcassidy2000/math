# An exact strong-tournament frontier for Chan–Pak

The [Chan–Pak conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) is equivalent to just these two infinite families:
1. every odd prime p except 7 is a Hamilton-path count;
2. 7p is a Hamilton-path count for every odd prime p≥5 other than 7.

In both families one may require the witness to be strongly connected, and may restrict the search for each target m to order at most floor(1+3 log_5 m), using [Busch's lower bound](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3). This reduces the target list, not the hard proof of either prime family.

**Why the list is exact.** The strong components of a tournament are totally ordered, and its directed Hamiltonian paths are concatenations of a path in each component. Thus the spectrum is multiplicatively closed by ordered join. Prime target p must already occur in a strong component. For a target 7p with p≥5 and p≠7, any nontrivial factorization would require a component with count 7, which is impossible. Now let m=7^v u, 7∤u. If v=0, use prime witnesses. If v≥2, express v as 2a+3b and multiply witnesses for 49 and 343, then multiply by u. If v=1 and u has a prime divisor p≥5, take 7p and multiply by the rest. If v=1 and u=3^j with j≥2, use 63 followed by j−2 copies of the three-cycle. The only leftover positive odd targets are 7 and 21, the conjecture's excluded values.

The three finite exceptions to the reduction (49,63,343) have the following explicit witnesses. Number vertices from zero, list pairs i<j in lexicographic order, and set bit k if i→j for the kth pair. These are **not new represented values**; the masks make the reduction standalone.

```js
for(const [n,mask,target] of [[7,958539,49],[8,47314238,63],[8,104953385,343]]){
 const a=new Uint16Array(n);let k=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++,k++)
  if(mask>>k&1)a[i]|=1<<j;else a[j]|=1<<i;
 const d=new Uint32Array(n*(1<<n));
 for(let i=0;i<n;i++)d[n*(1<<i)+i]=1;
 for(let s=1;s<1<<n;s++)for(let i=0;i<n;i++){
  const w=d[n*s+i];if(!w)continue;
  for(let h=a[i]&~s;h;h&=h-1){const b=h&-h,j=31-Math.clz32(b);d[n*(s|b)+j]+=w;}
 }
 if(d.slice(d.length-n).reduce((a,b)=>a+b,0)!==target)throw Error(target);
}
```

The useful structural distinction is between a strong component, which must create each atomic count, and directed gluing, which can only multiply counts. The [linked Steiner paper](https://arxiv.org/abs/2612.22610) is about approximation algorithms: reachability gluing is an analogy, not a path-count identity. Likewise, an equivalence between Collatz convergence and tower recurrence would need to handle divergent positive Collatz orbits, not only additional cycles.

# A quantitative Poisson approximation for rare Rule 30 right-edge certificates

For the fair-input right-edge certificate \(I_t(j)\) from the [pair and run laws](https://github.com/eliottcassidy2000/math/commit/d401470cfd28ea000880b7d58dd5846ef1b191c9), put \(p=2^{-t}\) and let \(W\) count successes in any \(M\)-point set of integer positions. Put \(\lambda=Mp\). Then, uniformly in \(M\) and the set of positions,
\[
 d_{\mathrm{TV}}(W,\mathrm{Pois}(\lambda))\le
 \min(1,\lambda)\left[(12t-10)2^{-t}
       +48(1-2^{-15})^{\lfloor(t-1)/15\rfloor}+2^{-10}\right].
\]
In particular the limiting error allowance is below one tenth of a percentage point. This is not a full unthinned Poisson limit. The \(2^{-10}\) term comes only from lags larger than the certified strip range.

There is a full Poisson approximation for an independent thinning: if every candidate is retained independently with probability \(\theta\), put \(\lambda=M\theta p\). Then
\[
 d_{\mathrm{TV}}(W_\theta,\mathrm{Pois}(\lambda))
 \le 2\min(1,\lambda)\theta\big[(6t-5)p+2\big].
\]
Alternatively select deterministic comparison sites with minimum separation \(a\ge1\); the unthinned count on those selected sites has
\[
 d_{\mathrm{TV}}(W,\mathrm{Pois}(\lambda))\le
 \min(1,\lambda)\big[(12t-10)p+2^{\,3-\max(1,\lceil a/2\rceil)}\big].
\]
Thus the error vanishes whenever \(\theta\to0\), or whenever \(a,t\to\infty\). The bounds allow a count with a bounded positive mean, as in rare-coupon scaling. They concern the unknown-input query model, not the fixed single seed.

## Two ways to charge a near shift

Each certificate is a function of an input interval of length \(2t-1\); dependence neighborhoods therefore have radius \(2t-2\). At odd distance the two pivot sets are disjoint and the joint probability is \(p^2\). At even distance \(2h\) with \(1\le h<t\), their union has \(t+h\) distinct leftmost pivots. Select one required zero per pivot; solving their equations in decreasing pivot order proves the upper bound \(p2^{-h}\), regardless of the dependencies among discarded samples. It is uniform in all even lags.

At the twelve even distances \(2,4,\ldots,24\), there is a second bound from the conditional half-strip. Fix zero on its left lane and drive lane 1 by iid fair input, as in the pair-law proof. A state is *safe* while its target lane \(d\) is zero. Rank one means that the next step forces failure of that certificate; higher rank means at least one of the two choices of the next drive bit leads to strictly lower rank. The finite certificate below computes all ranks via synchronous backwards reachability. Its successive maximum ranks are
\[
2,\ 4,\ 5,\ 7,\ 7,\ 8,\ 10,\ 12,\ 12,\ 13,\ 14,\ 15.
\]
Thus from *any* safe state at any of these lags, a prescribed sequence kills survival in at most 15 steps, with probability at least \(2^{-15}\). Iterating in disjoint blocks yields joint probability at most \(p\eta_t\), with \(\eta_t=(1-2^{-15})^{\lfloor(t-1)/15\rfloor}\). The probability that the target lane starts 0 could further halve this estimate but is not required.

## Poisson bounds

Use the local-dependence [Arratia–Goldstein–Gordon bound, Theorem 1](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG.pdf), with \(b_3=0\). In the convention \(d_{\mathrm{TV}}=\sup_A|P(A)-Q(A)|\) the bound \(2\min(1,\lambda^{-1})(b_1+b_2)\) suffices. For a site there are at most \(4t-3\) neighborhood sites including itself, and at most \(2(t-1)\) odd-distance partners. These give \(b_1+b_{2,\mathrm{odd}}\le \lambda(6t-5)p\). The certified short even lags contribute at most \(24\lambda\eta_t\). The others contribute at most \(2\lambda\sum_{h\ge13}2^{-h}=2^{-11}\lambda\), giving the first bound.

For independent thinning, every distinct pair acquires a factor \(\theta^2\), while the mean acquires one factor \(\theta\). Using \(2\sum_{h\ge1}2^{-h}=2\) gives the second bound. For deterministic separation, only even lags \(h\ge\max(1,\lceil a/2\rceil)\) can contribute, and the same geometric sum gives the third. No independence approximation was used for even pairs.

## Exact finite certificate

Use \(d-1\) low bits for the interior lanes left to right. Compute the simultaneous deterministic update with lane 0 and lane \(d\) set to zero. The first bit is then replaced by the independent drive, and the newly updated bit immediately above the mask tests exit. The scan certifies the escape rank on every state of each of the twelve finite strips, including all \(2^{23}\) states at \(d=24\).


```js
function escape(d){
 const N=1<<(d-1),mask=N-1,rank=new Uint8Array(N);
 let left=N;
 for(let h=1;h<=32;h++){
  let count=0;
  for(let x=0;x<N;x++)if(rank[x]===0){
   const y=(x<<2)^((x<<1)|x), z=y&mask&~1;
   if((y&N)||(rank[z]>0&&rank[z]<h)||(rank[z|1]>0&&rank[z|1]<h)){
    rank[x]=h;count++;
   }
  }
  left-=count;
  if(!left)return h;
  if(!count)throw Error('closed safe class for '+d);
 }
 throw Error('escape depth exceeded');
}
const depths=Array.from({length:12},(_,i)=>escape(2*i+2));
const want=[2,4,5,7,7,8,10,12,12,13,14,15];
if(String(depths)!==String(want))throw Error('wrong depths');
console.log(depths);
```

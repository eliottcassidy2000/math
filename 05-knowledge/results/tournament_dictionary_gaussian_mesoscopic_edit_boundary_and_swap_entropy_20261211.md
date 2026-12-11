# Mesoscopic Gaussian tournament exits have a trimmed-tail and swap-entropy law

**PROVED (Gaussian circulation).** Let \(s=s_n\to\infty\) with \(s/n\to0\), and require a designated \(s\)-vertex side to be made a sink. Put \(u=\Phi^{-1}(1-s/n)\) and \(\sigma^2=1/4-1/(2\pi)\). If \(C_n(s)\) is the minimum number of reversals, then
\[
 \frac{s(n-s)/2-C_n(s)}{\sigma\sqrt n\,s}
      = u+\frac{1+o_{\mathbb P}(1)}u.
\]
This is the mesoscopic regime between [Hardy's fixed-size Poisson sums](hardy_gaussian_tournament_multivertex_edit_boundary_20261211.md) and the [uniform macroscopic profile](https://github.com/eliottcassidy2000/math/commit/d0414682901278a7dac8a1cd2ffb48e871b41ad5). On the finer scale \(\sigma\sqrt n\,s/u\), the *least additional cost* of replacing a fraction \(\delta\in[0,1]\) of the optimal side converges to
\[
 L(\delta)=(1+\delta)\log(1+\delta)+(1-\delta)\log(1-\delta)
\]
(with \(0\log0=0\)), uniformly in the replacement fraction. Thus \(o_{\mathbb P}(\sqrt n\,s/u)\) cost error forces \(o_{\mathbb P}(s)\) replacements, although an arbitrary set making \(o(s)\) replacements need not itself have small cost.

## Intermediate-tail law for the scores

Write \(X_i=((n-1)/2-d_i^+)/(\sigma\sqrt n)\). The [rare-star coupling](tournament_dictionary_gaussian_circulation_boundary_gumbel_20261211.md) compares one or two such scores with independent standardized iid sums, with high-probability error \(O(n^{-1/4}\log n)\) and failure \(O(n^{-K})\) for arbitrarily fixed \(K\). The same exponential-tilt argument there is uniform over \(1\le z\le C\sqrt{\log n}\) for each fixed \(C\): the cumulant remainder is \(O((1+z^3)/\sqrt n)\) and the tilted normal integral is of order \(1/(1+z)\). The score-comparison shift times \(z\) is \(o(1)\), and \(K\) can be chosen larger than the polynomial rare-tail exponents in this threshold range. Hence one-score and two-score tails have relative Gaussian asymptotics there.

Since \(s\to\infty\), \(u\le\sqrt{2\log n}\), and \(u\to\infty\). For fixed real \(x\), the normal tail at \(u+x/u\) is \((s/n)e^{-x}(1+o(1))\). Let \(N_x\) count \(X_i>u+x/u\). Its first and second factorial moments by the tail estimates give \(N_x/s\to e^{-x}\) in probability. Monotonicity gives uniform convergence on compact \(x\)-intervals to the continuous limit. For \(x\ge0\) up through \(u+x/u=C\sqrt{\log n}\), the expected normalized count is bounded by a constant times \(e^{-x}\), using \(\bar\Phi(u+x/u)\le e^{-x}\bar\Phi(u)\). Beyond that threshold the single-score tail is at most \(n^{-4}\) for large enough fixed \(C\), and the deterministic possible \(x\) range is \(O(\sqrt{n\log n})\). Thus tail integration and Markov give
\[
 s^{-1}\sum_i u(X_i-u)_+ = \int_0^\infty (N_x/s)\,dx\longrightarrow1
\]
in probability. The \(s\)-th largest \(X_i\) is \(u+o_{\mathbb P}(1/u)\), by applying the count convergence at fixed positive and negative \(x\). Since \(N_0=s+o_{\mathbb P}(s)\), replacing the sum of excesses above \(u\) by the sum over the top \(s\) entries changes it by \(o_{\mathbb P}(s/u)\): the entries added or removed lie between \(u\) and the cutoff. This proves the trimmed-tail law. The deterministic sorted-score formula converts it to the cut saving.

## Cost of leaving the optimal side

In decreasing \(X\)-order, the minimum penalty to replace \(r\) vertices consists of removing ranks \(s-r+1,\dots,s\) and adding \(s+1,\dots,s+r\). It is exactly the difference of those two \(X\)-sums, multiplied by \(\sigma\sqrt n\). For fixed \(y>0\), the order statistic at rank \(\lfloor sy\rfloor\) is \(u-(\log y+o_{\mathbb P}(1))/u\); use the count limit and monotonicity. This holds uniformly on compact \(y\)-intervals in \((0,\infty)\). Thus for \(r/s\to\delta<1\), the normalized penalty converges to
\[
 -\int_{1-\delta}^1\log y\,dy+\int_1^{1+\delta}\log y\,dy=L(\delta).
\]
For \(\delta=1\), the penalty in \(X\) units is twice the top-\(s\) sum minus the top-\(2s\) sum. Apply the trimmed-tail theorem twice, using \(u_{2s}=u-(\log 2+o(1))/u\); it gives \(2\log 2=L(1)\). The discrete penalty increases with \(r\), so convergence at grids and continuity give uniform convergence. The small-\(\delta\) penalty is \(\delta^2+O(\delta^4)\) in the limiting profile; no uniform expansion at microscopic or fixed numbers of swaps is claimed.

The same laws hold for making a side a source by reversal symmetry. If both sides must have size at least \(s\), the minimum is attained at size \(s\) or \(n-s\) with high probability in this regime: on the all-score concentration event the ordered cost increases up to \(n/3\), by its increment \(d_{j+1}^+-j\), and analogously from the other endpoint. All central cuts have order \(n^2\) cost while the prescribed mesoscopic cut costs \(o(n^2)\). Taking the better of the two tail sums leaves the displayed mesoscopic expansion unchanged.

## Replay

Node: 10,724 finite optimal-swap comparisons in all labelled tournaments on two to five vertices. The probability limit uses the rare-event argument, not a simulation.

```js
const pc=x=>{let t=0;for(;x;x&=x-1)t++;return t};let checked=0;
for(let n=2;n<=5;n++){
 const edges=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
 for(let mask=0;mask<1<<edges.length;mask++){
  const out=Array(n).fill(0);edges.forEach(([i,j],k)=>{if(mask>>k&1)out[i]|=1<<j;else out[j]|=1<<i});
  const d=out.map(pc), ids=Array.from({length:n},(_,i)=>i).sort((i,j)=>d[i]-d[j]||i-j), scores=ids.map(i=>d[i]);
  for(let s=1;s<n;s++){
   let opt=0;for(let i=0;i<s;i++)opt|=1<<ids[i];
   const cost=S=>out.reduce((z,x,i)=>z+((S>>i&1)?pc(x&~S):0),0), c=cost(opt);
   const vals=Array(Math.min(s,n-s)+1).fill(Infinity);
   for(let S=1;S<1<<n;S++)if(pc(S)===s){const r=pc(S&~opt);vals[r]=Math.min(vals[r],cost(S)-c);}
   for(let r=0;r<vals.length;r++){
    let w=0;for(let i=0;i<r;i++)w+=scores[s+i]-scores[s-1-i];
    if(w!==vals[r])throw Error([n,mask,s,r,w,vals[r]]);checked++;
   }
  }
 }
}
console.log({checked});
```

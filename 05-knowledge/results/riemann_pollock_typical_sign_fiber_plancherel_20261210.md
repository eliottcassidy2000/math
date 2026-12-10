# Typical sign-fiber Plancherel improves Pollock word mixing

2026-12-10. The [arithmetic-group Plancherel bound](pollock_vertical_word_total_variation_information_windows_20261210.md) gives variation convergence through \((1/\log_2 18-\epsilon)\log_2 p\). Conditioning its analysis on the **actual sign fibers**, then retaining the typical number of even cubics, improves the proven range to
\[
                L\le (1/\log_2 12-\epsilon)\log_2 p
                  =(0.2789429456\ldots-\epsilon)\log_2 p .
\]
This is valid in both twists for the entire seven-symbol word law. The known support obstruction above \((0.5212960\ldots+\epsilon)\log_2p\) is unchanged. Neither bound concerns integer Pollock representations.

## The correct orthogonal chart on each sign fiber

Use the [growing-menu trace inputs](https://github.com/eliottcassidy2000/math/commit/bf4237f30d3e8adcb3745eed8ebcb196e682309d) and resolve the quadratic short-edge signs including both boundaries, as in the earlier history calculation. There are \(B=2^{L+2}\) ideal equiprobable sign vectors \(s\). Conditional on \(s\), odd cubics have the fixed transposition class; each of the \(M(s)\) even cubics independently has class identity with probability \(1/3\) or 3-cycle with probability \(2/3\). Write \(\theta\) for the dimension-two standard character of \(S_3\). On an even coordinate its values are 2 and −1, so \(\theta/\sqrt2\) is centered with variance one. The products
\[
                   \phi_J=\prod_{i\in J}\theta_i/\sqrt2 ,
                   \qquad J\subseteq \{i:\ i\text{ even at }s\}
\]
are the orthonormal basis of that sign fiber. This basis uses neither the impossible even outcomes of odd cubics nor independent coordinates the sign graph does not provide.

Let \(\sigma\) be the signed difference between arithmetic and ideal probability on the resolved histories, with its correct total mass zero (omit discriminant zeros as in the trace law). For each \(s,J\) we have
\[
        \left|\int 1_s\phi_J\,d\sigma\right|
                  \ll (L+1)p^{-1/2}\,2^{|J|/2}.
\]
To see this, Fourier expand \(1_s\) in the \(L+2\) quadratic signs, with coefficient absolute sum one. Each summand is a quadratic twist of the same tensor product of \(|J|\) standard representations. The tensor has dimension \(2^{|J|}\); the normalization divides by \(2^{|J|/2}\). The sheaves are tame on the common open curve with \(O(L+1)\) deleted points, so the trace bound from [Deligne's weight estimate](https://numdam.org/articles/10.1007/BF02684780/) has the displayed dimensional size. The geometric-invariant term is the ideal sign/class expectation. Normalizing after removing the omitted branch points costs only \(O((L+1)/p)\) times the sup norm, absorbed here. In particular, expanding a full sign indicator has no exponential *coefficient norm* cost; using it to normalize a fiber will still cost its small ideal mass.

For a set \(\mathcal G\) of sign fibers with \(M(s)\le m_0\), Parseval on these fibers gives
\[
 \sum_{h:\ s(h)\in\mathcal G}\frac{\sigma(h)^2}{P(h)}
   = B\sum_{s\in\mathcal G}\sum_J\left|\int 1_s\phi_J\,d\sigma\right|^2
   \ll (L+1)^2p^{-1} B^2 3^{m_0}.
\]
Here \(\sum_J2^{|J|}=3^{M(s)}\), and at most \(B\) signs are retained. Cauchy–Schwarz therefore gives
\[
     d_{\rm TV}(q_{p,L},P_{\rm word})
       \le \Pr(M>m_0)+O\!\left((L+1)p^{-1/2}2^L3^{m_0/2}\right).
\]
Indeed the variation restricted to the retained fibers is bounded by the square-root error, and the difference of the two omitted masses is controlled by that same retained error. Projection to the observed word can only reduce variation. The result is a word-distribution estimate, not just a count of certified histories.

## Threshold and separate normal mass bound

In the model the \(2L\) evenness bits are affine translates of distinct nonzero linear forms on the \(L+2\) independent signs. Thus \(EM=L\) and \(\operatorname{Var}M=L/2\). Taking \(m_0=(1+\delta)L\) gives the threshold \(1/\log_2 12\) by choosing a sufficiently small fixed \(\delta>0\). Bounded lengths follow from the fixed trace estimate. The gain over \(18^L\) comes from summing \(3^{M(s)}\) only at typical signs; rare sign sheets no longer set the cost.

More precisely put \(n=\log_2 p\) and \(A=\log_2 12\). At \(L=n/A+b\sqrt n+O(1)\), choose \(m_0\) as the integer part of \((n-2L-6\log_2 n)/\log_2 3\). The trace term tends to zero, and the finite-range central limit theorem for \(M\) yields
\[
           \limsup d_{\rm TV}(q_{p,L},P_{\rm word})
              \le \Phi\!\left(\frac{\sqrt{2A^3}}{\log_2 3}\,b\right).
\]
The slope is \(6.0565168\ldots\). As before this normal curve describes the mass bound for the chosen certificate; it does not assert an actual transition of the word law at this length.

## Replay

Verify the exact sign means and variances for both twists, and the unnormalized even-fiber Gram identity with its \(3^M\) cost.

```js
const sign=(x,j)=>(x>>j)&1;
for(let L=1;L<=12;L++)for(const e of [0,1]){
 let n=2**(L+2),m=0,m2=0;
 for(let s=0;s<n;s++){let M=0;for(let i=1;i<=L;i++){
  M+=+(sign(s,i)===e)+((sign(s,i-1)^sign(s,i+1))===e);
 }m+=M;m2+=(M-L)**2;}
 if(m!==n*L||2*m2!==n*L)throw Error([L,e,m,m2]);
}
for(let M=0;M<=5;M++){
 const N=1<<M;
 let energy=0;
 for(let S=0;S<N;S++){
  let cost=1;for(let b=S;b;b&=b-1)cost*=2;
  energy+=cost;
  for(let T=0;T<N;T++){
   let g=0;
   for(let x=0;x<N;x++){let f=1;for(let k=0;k<M;k++){
    const z=sign(x,k)?-1:2;if(sign(x,k))f*=2;
    if(sign(S,k))f*=z;if(sign(T,k))f*=z;
   }g+=f;}
   if(g!==(S===T?3**M*cost:0))throw Error([M,S,T,g]);
  }
 }
 if(energy!==3**M)throw Error([M,energy]);
}
const A=Math.log2(12),b=Math.log2(3);
console.log({threshold:1/A,gaussianSlope:Math.sqrt(2*A**3)/b,signChecks:24,gramSizes:[0,1,2,3,4,5]});
```

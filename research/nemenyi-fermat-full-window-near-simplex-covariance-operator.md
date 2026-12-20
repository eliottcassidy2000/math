# The full-window covariance is within O(p^−1/2) of a simplex in operator norm

Take the local Haar Brownian model with $p=8k+1$ prime and the full split into $q=p-1$ windows. The [two-character formula](https://github.com/eliottcassidy2000/abstract-structures/blob/564bc28990595319b8f069c7df312839a6ab2be4/abstract-concepts/fermat-local-full-window-correlation-two-character-rule.md) gives many positive off-diagonal entries, so the windows are not exactly a simplex. Nevertheless if $R$ is their correlation matrix and $S$ is the correlation matrix of the regular simplex on $q$ vertices, then
$$
\|R-S\|_{2\to2}\le
\frac{p^{3/2}+2q/(q-1)}{(q-1)T-2},
\qquad T=1+\frac{(p+1)^2}{2p}.
$$
In particular the difference is at most $(2+o(1))/\sqrt p$. This is a bound on the **entire covariance operator**, not just each pair. The constant 2 is asymptotically attained in absolute deviation by the first Fourier mode. This is a statement about a local Haar model, not Fermat primality.

## Proof

Write $c=(q-1)T-2$. The off-diagonal correlation at lag $d$ is
$$
-[T+(p-d)\chi(d)+(d+1)\chi(d+1)]/c.
$$
To check the denominator from the two-character formula, use the zero row sum (the centered sum of the windows vanishes in the limit). The sum of $(p-d)\chi(d)$ for $1\le d\le p-2$ is $-1$, since the complete sum through $p-1$ vanishes by the reflection $d\mapsto p-d$. The second character term has the same sum. For nonzero Fourier index $j$ put $\theta=2\pi j/q$. The second term is the reflected first term on the lag circle, so
$$
\lambda_j=1+T/c-(2/c)\Re\sum_{d=1}^{p-2}(p-d)\chi(d)e^{i\theta d}.
$$

The key is to complete the weighted sum by reflection **before** estimating it. Set $x=d/p$ and use the periodic function, on $0\le x\le1$,
$$
g(x)=(1-x)e^{i\theta x}+xe^{i\theta(x-1)}.
$$
Since $p=q+1$ and $\chi(p-d)=\chi(d)$, reflecting the completed sum gives
$$
2\Re\sum_{d=1}^{p-2}(p-d)\chi(d)e^{i\theta d}
=p\sum_{d=0}^{p-1}\chi(d)e^{2\pi i jd/p}g(d/p)-2.
$$
The $-2$ corrects the removed endpoint $d=p-1$. The Fourier coefficients of $g$ are
$$
a_\ell=\int_{-1}^1(1-|u|)e^{i(\theta-2\pi\ell)u}\,du
=\left(\frac{\sin((\theta-2\pi\ell)/2)}{(\theta-2\pi\ell)/2}\right)^2.
$$
They are nonnegative and sum to $g(0)=1$. Thus the completed expression, divided by $p$, is a convex combination of the complete Gauss sums at frequencies $j+\ell$. Those sums vanish at frequency zero and have modulus $\sqrt p$ otherwise (squaring the modulus and substituting $x=ty$ gives $p$ by additive orthogonality). It follows that
$$
|\lambda_j-[1+(T+2)/c]|\le p^{3/2}/c.
$$
The simplex eigenvalue on the zero-sum space is $q/(q-1)$, at distance $2q/((q-1)c)$ from the displayed center. Both matrices kill constants. This proves the bound. At $j=1$ the coefficient $a_0$ tends to one, so the completed sum has modulus $(1+o(1))\sqrt p$. The center shift is negligible and gives the asserted leading constant for the absolute deviation.

## Numerical illustration

These are floating-point checks of the nonconstant eigenvalue extremes, not inputs to the bound.

| Prime | Minimum | Maximum |
|---:|---:|---:|
| 17 | 0.63463716 | 1.45838492 |
| 257 | 0.88017239 | 1.12770607 |
| 65537 | 0.99220306 | 1.00782746 |

```js
function spectrum(p){
 const q=p-1,X=new Int8Array(p).fill(-1);X[0]=0;
 for(let i=1;i<p;i++)X[i*i%p]=1;
 const T=1+(p+1)**2/(2*p),c=(q-1)*T-2;
 const a=Float64Array.from({length:q},(_,d)=>d?-(T+(p-d)*X[d]+(d+1)*X[d+1])/c:1),b=new Float64Array(q);
 for(let i=1,j=0;i<q;i++){let k=q>>1;for(;j&k;k>>=1)j^=k;j^=k;if(i<j)[a[i],a[j]]=[a[j],a[i]];}
 for(let len=2;len<=q;len*=2)for(let i=0;i<q;i+=len)for(let j=0;j<len/2;j++){
  const angle=2*Math.PI*j/len,x=a[i+j],y=b[i+j],u=a[i+j+len/2],v=b[i+j+len/2],s=Math.cos(angle),t=Math.sin(angle),h=s*u-t*v,k=t*u+s*v;
  a[i+j]=x+h;b[i+j]=y+k;a[i+j+len/2]=x-h;b[i+j+len/2]=y-k;
 }
 if(Math.abs(a[0])>1e-10||b.some(y=>Math.abs(y)>1e-9))throw Error("circulant");
 let lo=Infinity,hi=-Infinity;for(let i=1;i<q;i++){lo=Math.min(lo,a[i]);hi=Math.max(hi,a[i]);}
 return [p,lo,hi];
}
for(const p of [17,257,65537])console.log(spectrum(p)); // radix-2 FFT needs p-1 a power of two
```

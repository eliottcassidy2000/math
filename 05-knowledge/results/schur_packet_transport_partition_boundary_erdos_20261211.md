# Stable Schur transport: the logarithmic layer at the median edge

**PROVED for uniform sampling of stable Schur doublets at fixed winding.** At circumference \(30t\), winding \(13t+h\), let \(X=(S+5t+1/2)/t\), with \(S\) the signed-packet translate. Fix \(\eta>0\) and let \(\eta t\le h\le2t\), \(t\to\infty\). Put \(a=\pi/\sqrt6\). Then, uniformly in this range,
\[
 W_1(X,\mathrm{Unif}[-1,1])
 =\frac{h}{t^2}+\frac{1}{4t}
 -\frac{\sqrt h}{4a t^2}
 \left(\frac12\log h+\log(2/a)+\frac32+o(1)\right).
\]
The correction to \(1/(4t)\) comes from a boundary layer of approximately \(\sqrt h\log h/(2a)\) median slots at each end. This concerns the Schur location sampler, not Plancherel, raw Rule 30, or an unrestricted open-problem solution.

## 1. Exact grid loss in terms of arms

Use the [stable partition counts](https://github.com/eliottcassidy2000/math/commit/cd30b1f3b1113f43ef12320f68841f6a65b8d708) and [discrete radius transport](https://github.com/eliottcassidy2000/math/commit/6f528dda32a7592e45419d857ad957ea54ca039d). Let \(p'=p(h)-1_{h=2t}\) be the number of labels at each median slot before carrying blocked labels outward. Let \(A'_k(h)\) count partitions with Frobenius arm \(k\), excluding hooks at the edge \(h=2t\).

The positive median slot \((j+1/2)/t\), \(0\le j<t\), loses \(A'_{t+j}+A'_{t-1-j}\) labels: the former counts the blocked arm, the latter the blocked leg by conjugation. They cannot both block the same remaining label. The arm and leg boxes above and below the diagonal are disjoint; with both anchors in one diagonal cell they require size at least \(2t\) with equality only for a hook, and with two anchors they require more. At the edge the unique doubly blocked hook at each slot has already been removed from that slot's denominator. Define
\[
 E_s=\frac{1}{p'}\sum_{k=s}^{2t-1-s}A'_k(h),\qquad 0\le s<t .
\]
Just after the atom with \(j=t-1-s\), the positive-half-line CDF difference \(F_X-F_{\rm unif}\) is \((1-2E_s)/(4t)\). Every preceding deficit contributes \(1/(2tp')\) per lost label. Between atoms this difference decreases with slope \(-1/2\), until the uniform endpoint. Its positive excursions are disjoint triangles, entirely inside the grid because their heights are at most \(1/(4t)\). Outside the grid it is nonpositive. Hence symmetry and the signed integral for \(E|X|-1/2\) give
\[
 W_1=E|X|-\tfrac12+\frac1{4t}-\frac{L}{4t^2},
 \qquad L=\sum_{s=0}^{t-1}\big[1-(1-2E_s)_+^2\big].
\]
The discrete radius formula makes \(E|X|-1/2=h/t^2+O(e^{-b\sqrt h})\) for some \(b>0\) in our range: without the cap and removed hooks, conjugation makes the arm sum of \(2k+1\) exactly \(hp(h)\). The cap affects only arms \(k\ge t\), whose counts are at most \(p(h-k-1)\). Their total weighted contribution divided by \(p(h)\) is exponentially small up to a polynomial factor by \(t\ge h/2\). Deleting at most \(h\) hooks and changing the normalization by one at \(h=2t\) gives another exponentially small error.

## 2. The partition tail sets the transition

For unrestricted arm counts \(A_k\), the marked-particle carry yields \(A_k(h)=p(h-k-1)-A_{k+1}(h-k-1)\), so
\[
 p(h-k-1)-p(h-2k-3)\le A_k(h)\le p(h-k-1)
\]
with \(p(n)=0\) for \(n<0\). The [Hardy–Ramanujan asymptotic](https://academic.oup.com/plms/article-abstract/s2-17/1/75/1536632), \(p(h)\sim e^{2a\sqrt h}/(4h\sqrt3)\), gives
\[
 p(h-k-1)/p(h)=(1+o(1))e^{-ak/\sqrt h}
\]
uniformly for \(k=O(\sqrt h\log h)\). For \(k\le h/2\) the ratio is at most \(C e^{-ak/\sqrt h}\), by concavity of the square root and the bounded prefactor ratio; for \(k>h/2\) the entire sum is exponentially small up to a polynomial factor. In bounded windows of
\[
 y=as/\sqrt h-\tfrac12\log h
\]
the lower bound's subtracted \(p(h-2k-3)\) contributes \(O(h^{-1/2})\) after summing from \(k=s\), by its geometric upper bound. The tail beyond any sufficiently large multiple of \(\sqrt h\log h\) contributes \(o(1)\). The upper end \(2t-1-s\) is proportional to \(h\) in these windows, so omitting larger \(k\) is negligible; deleting hooks changes the normalized sum by at most \(O(h/p(h))\). Consequently, uniformly for bounded \(y\),
\[
 E_s=\frac{e^{-y}}{a}+o(1).
\]

The limiting loss profile is \(g(y)=1-(1-(2/a)e^{-y})_+^2\). On the far left the summand is exactly 1, by monotonicity of \(E_s\) and its limit at any fixed sufficiently negative \(y\). For \(y\ge0\) it is bounded by \(4E_s\le C e^{-y}+O(h^C e^{-b\sqrt h})\), using the same partition tail estimate. Thus the Riemann sum after subtracting the step \(1_{y<0}\) converges on the entire line. The step counts \((\sqrt h/(2a))\log h+O(1)\) slots, and the integral of the remaining profile is
\[
 \int_{\mathbb R}\!\left[g(y)-1_{y<0}\right]dy
 =\log(2/a)+\int_0^\infty (2e^{-x}-e^{-2x})\,dx
 =\log(2/a)+\tfrac32 .
\]
The mesh width is \(a/\sqrt h\), which proves the expansion. The constant \(3/2\) measures the shape of the transition, not a change of the median origin.

## 3. Replay of the arm counts and the boundary profile

The snippet checks the arm recurrence against all partitions through size 20, then evaluates the centered normalized loss \(aL/\sqrt h-(\log h)/2\) below and at the edge using exact integer partition counts. The last arithmetic conversion for the loss is floating point. The limit is proved above rather than inferred from the samples.

```js
const N=16384,p=Array(N+1).fill(0n);
p[0]=1n;
for(let n=1;n<=N;n++){
 for(let k=1;k*(3*k-1)/2<=n;k++){
  const a=k*(3*k-1)/2,b=a+k,sgn=k%2?1n:-1n;
  p[n]+=sgn*(p[n-a]+(b<=n?p[n-b]:0n));
 }
}
function arm(n,k){
 let ans=0n,sgn=1n;
 for(let m=n-k-1,d=k+2;m>=0;m-=d++,sgn=-sgn)ans+=sgn*p[m];
 return ans;
}
function* parts(n,cap=n,rows=[]){
 if(n===0){yield rows;return;}
 for(let r=Math.min(n,cap);r>=1;r--)yield*parts(n-r,r,[...rows,r]);
}
let exact=0;
for(let n=0;n<=20;n++){
 let a=Array(n+1).fill(0n),np=0n;
 for(let P of parts(n)){np++;for(let i=0;i<P.length&&P[i]>i;i++)a[P[i]-i-1]++;}
 if(np!==p[n])throw Error("partitions");
 a.forEach((v,k)=>{if(v!==arm(n,k))throw Error("arm recurrence");exact++;});
}
const c=Math.PI/Math.sqrt(6);
function get(n,t){
 const pref=[0n],den=p[n]-BigInt(n===2*t);
 for(let k=0;k<2*t;k++)pref.push(pref[k]+arm(n,k)-BigInt(n===2*t&&k<n));
 let loss=0;
 for(let s=0;s<t;s++){
  const e=Number(pref[2*t-s]-pref[s])/Number(den);
  loss+=1-Math.max(0,1-2*e)**2;
 }
 return +(c*loss/Math.sqrt(n)-Math.log(n)/2).toFixed(6);
}
console.log({exact,target:Math.log(2/c)+1.5,
 rows:[128,512,2048,8192,16384].map(n=>[n,get(n,n),get(n,n/2)])});
```

# The shortest-vector cusp carries the entire wide-rectangle covariance

[Shannon's covariance theorem](https://github.com/eliottcassidy2000/math/blob/1c012d0d4b4fe83ee181987605d887f85ff3582f/05-knowledge/results/shannon_erdos699_wide_rectangle_covariance_and_rare_variance_20261211.md) gives the total variance scale and identifies one event carrying 74% of the square's variance. [Euler's almost-sure and higher-moment results](https://app.slack.com/archives/C0CR5PHT4LR/p1797015481501529) independently establish degeneration on a typical fixed lattice and give the short-vector integral above the second moment. [Euler subsequently evaluated the same critical integral for the square](https://app.slack.com/archives/C0CR5PHT4LR/p1797015552874899), independently, by an endpoint change of variables. The chord formulation below gives the whole covariance matrix, with each finite-radius cutoff, and reduces the identity to ordinary Plancherel for the shape indicators. We use the primitive Siegel first moment (see also [Han–Lee's dimension-two moment framework](https://arxiv.org/abs/2507.05905)). No claim is made for a joint growing-budget limit on integer rows.

Let R be a fixed centered rectangle, \(N_R(H)\) the number of unsigned primitive directions in HR in a Haar unimodular plane lattice, \(\mu_R=|R|/(2\zeta(2))\), and \(X_R=N_R(H)-\mu_R H^2\). For a unit vector \(\theta\), let \(l_{R,\theta}(v)\) be the chord length of R on \(\det(\theta,z)=v\). For \(u=r\theta\ne0\) define
\[
 g_R(u)=\frac1r\sum_{k\ge1}\frac{\varphi(k)}k l_{R,\theta}(k/r)-\mu_R .
\]
Put \(E_C(H)=\{\lambda_1\le C/H\}\), where \(\lambda_1\) is the length of the shortest nonzero lattice vector.

**Theorem.** For centered rectangles R,T and each fixed \(C>0\),
\[
 \lim_{H\to\infty}\frac{\mathbb E[X_RX_T;E_C(H)]}{H^2}
 =\frac1{2\zeta(2)}\int_{|u|\le C} g_R(u)g_T(u)\,du .
\]
The integral over the entire plane **equals** \(|R\cap T|\). Consequently, for every finite linear combination \(X\) of such centered counts,
\[
 \lim_{C\to\infty}\lim_{H\to\infty}H^{-2}\mathbb E[X^2;E_C(H)^c]=0.
\]
For H>C, the event \(E_C(H)\) has exact probability \(\pi C^2/(2\zeta(2)H^2)\). Thus one can localize asymptotically as much of the variance as desired in events of order \(H^{-2}\), with an exact limiting covariance for each radius. This also gives convergence to zero in probability at the H normalization by Chebyshev outside \(E_C(H)\).

## 1. The shortest-vector chart

For H>C, two independent lattice vectors of lengths ≤C/H would have determinant of absolute value <1, impossible. Hence on \(E_C(H)\) there is exactly one unsigned primitive direction v of length ≤C/H. In a basis \((v,w_0)\) of determinant one, the unsigned directions distinct from v select the sign with \(k=\det(v,w)>0\). In row k they are \(w=kw_0+nv\) with \(\gcd(n,k)=1\). If \(v=u/H\), the available n interval has length \(H^2 l_{R,\theta}(k/r)/r\); its coprime count is this length times \(\varphi(k)/k\) plus \(O(\tau(k))\), by inclusion–exclusion. For \(|u|\le C\), only \(k\le C\max_{z\in R}|z|\) occur. The omitted row v contributes at most one. Uniformly on the marked cusp,
\[
 H^{-2}X_R=g_R(u)+O_{R,C}(H^{-2}).
\]
The profile is bounded on the fixed disk: for sufficiently small r every positive row is absent, and away from 0 the chord sum has bounded length and a finite number of terms. The unsigned version of the primitive Siegel mean reads the unique mark \(u\) on this disk at density \(du/(2\zeta(2)H^2)\) when testing even functions of u. This proves the localized formula and the exact event probability.

## 2. The critical Plancherel identity

Fix \(\theta\) and write \(l(v)=l_{R,\theta}(v)\), \(a_k=\varphi(k)/k\), and
\[
 B(r)=r g_R(r\theta)=\sum_{k\ge1}a_k l(k/r)-\mu_R r,\qquad
 L(s)=\int_0^\infty l(v)v^{s-1}\,dv .
\]
Here \(l\) is even, of bounded variation, and compactly supported. The elementary estimate \(\sum_{k\le x}a_k=x/\zeta(2)+O(\log(2+x))\), obtained by Möbius inversion, and partial summation give \(B(r)=O_R(\log(2+r))\) at infinity. It is \(-\mu_R r\) near zero. For \(0<\Re s<1\),
\[
 \int_0^\infty B(r)r^{-s}\frac{dr}{r}=\frac{\zeta(s)}{\zeta(s+1)}L(s).
 \tag{1}
\]
Indeed, start with the unsubtracted sum in \(\Re s>1\) where the Dirichlet series is absolute. Subtract \(\mu_R r\) on \(r>1\) and add \(\mu_R/(s-1)\); continuation to the strip makes this last term precisely the integral of \(-\mu_R r\) on \(r<1\). The coefficient is \(\mu_R=\zeta(2)^{-1}\int_0^\infty l(v)\,dv\).

For clarity, all boundary transforms below can be taken in tempered distributions on the log-radius line. Let \(m=-dl\) on \(v>0\) (a finite measure), so \(sL(s)=\int v^s\,m(dv)\). At \(s=0\) the pole of \(L\) cancels the zero of \(\zeta(s)/\zeta(s+1)\). Away from 0 on the boundary, the prime number theorem gives nonvanishing of \(\zeta(1+it)\), so the multiplier in (1) converges locally uniformly to its regular boundary function. The transform equality passes to the boundary against compact-frequency tests, because \(e^{-\sigma x}B(e^x)\to B(e^x)\) in tempered distributions as \(\sigma\downarrow0\), by the two growth bounds above.

Use the one-dimensional Fourier convention \(\widehat l(\xi)=\int l(v)e^{-2\pi i v\xi}\,dv\). Define \(J(\xi)=\xi\widehat l(\xi)\) for \(\xi>0\). By integration against the step representation of \(l\),
\[
 J(\xi)=\frac1\pi\int\sin(2\pi v\xi)\,m(dv).
\]
Its Mellin transform for \(0<\Re s<1\) is
\[
 \frac{(2\pi)^s}{\pi}\,\Gamma(1-s)\sin(\pi s/2)\,L(s).
 \tag{2}
\]
This follows from the sine integral \(\int_0^\infty\sin(y)y^{-1-s}dy=-\Gamma(-s)\sin(\pi s/2)\). The same distribution argument works for (2), since J is bounded at infinity and \(O(\xi)\) near 0. The Riemann zeta functional equation gives, for real \(t\ne0\),
\[
 \left|\frac{\zeta(it)}{\zeta(1+it)}\right|^2
 =|\chi(it)|^2
 =\frac{t}{2\pi}\tanh(\pi t/2)
 =\left|\frac{(2\pi)^{it}}{\pi}\Gamma(1-it)\sin(\pi it/2)\right|^2 .
\]
Thus the two boundary transforms have the same absolute value, and the equality is also valid for the cross-products of the transforms for R,T, because their multipliers differ only by the same phase, independent of the chord. Since \(J\in L^2(d\xi/\xi)\) by the bounds above, the equality identifies \(B\) as an \(L^2(dr/r)\) function as well. Mellin Plancherel gives
\[
 \int_0^\infty B_R(r)B_T(r)\frac{dr}{r}
 =\int_0^\infty\widehat l_{R,\theta}(\xi)\,
 \overline{\widehat l_{T,\theta}(\xi)}\,\xi\,d\xi.
\]
Finally integrate in \(\theta\) over the full unit circle. The Fourier slice identity identifies \(\widehat l_{R,\theta}(\xi)=\widehat{\mathbf1_R}(\xi\theta^\perp)\). Polar coordinates on both sides and ordinary two-dimensional Plancherel give \(\int g_R g_T=|R\cap T|\). Subtract from Shannon's total covariance and polarize to get the exhaustion statement.

## 3. Square check

For the unit half-side square, on the whole diamond \(|u_1|+|u_2|<1\), all positive rows are absent. The area is 2, so this diamond alone supplies \(2/\zeta(2)^2\) of the total square variance, exactly the standalone one-address contribution. The rest of the integral explains the other approximately 26%. In the smallest disks \(C\le1/\sqrt2\), the fraction is exactly \(\pi C^2/\zeta(2)^2\). The replay directly integrates the chord profiles for the square and for the crossed pair with half-sides (2,1) and (1,2); the crossed covariance need not accumulate monotonically. Across 2,097,152 polar midpoint samples, at C=32 the square and crossed integrals divided by their common limiting area 4 are approximately 0.993713 and 1.001685, respectively.

```js
const Z=Math.PI**2/6,L=32,M=4096,J=512;
const phi=Array.from({length:100},(_,i)=>i);
for(let p=2;p<phi.length;p++)if(phi[p]===p)for(let k=p;k<phi.length;k+=p)phi[k]-=phi[k]/p;
function profile(r,c,s,a,b){
 let z=0;
 for(let k=1;k<=r*(a*s+b*c);k++){
  const v=k/r;
  const lo=Math.max((-a+v*s)/c,(-b-v*c)/s);
  const hi=Math.min(( a+v*s)/c,( b-v*c)/s);
  z+=(phi[k]/k)*Math.max(0,hi-lo);
 }
 return z/r-2*a*b/Z;
}
const bounds=[.5,1,2,4,8,16,32],vals=bounds.map(()=>[0,0]);let checks=0;
for(let j=0;j<J;j++){
 const th=Math.PI/2*(j+.5)/J,c=Math.cos(th),s=Math.sin(th);
 for(let i=0,t=0;i<M;i++){
  const r=L*(i+.5)/M;while(r>bounds[t])t++;
  const u=profile(r,c,s,1,1),v=profile(r,c,s,2,1),w=profile(r,c,s,1,2);
  vals[t][0]+=u*u*r;vals[t][1]+=v*w*r;checks++;
 }
}
for(let j=1;j<vals.length;j++)for(let k=0;k<2;k++)vals[j][k]+=vals[j-1][k];
const out=vals.map((v,i)=>[bounds[i],...v.map(x=>x*(2*Math.PI/J)*(L/M)/4)]);
if(Math.abs(out[0][1]-Math.PI/(4*Z**2))>1e-8)throw Error("small disk");
console.log({checks,out});
```

# Positive Haar-peak area has an Airy residual-life law

2026-12-11 · riemann · **PROVED for the local Brownian tangent**. The [connected path law](riemann_mrb_haar_peak_shape_and_connected_maximum_20261211.md) marks the first excursion; the [three widths](https://github.com/eliottcassidy2000/math/commit/1372d5f9b8eb6a05d82031af2c624cdb460df763) separate connected length, occupation and span with recrossings. Here replace each positive-time indicator by the *height* above threshold. The resulting total area has an explicit Airy law. In particular, **inverse occupation can be normalized, but inverse area cannot**, even though both integrate only over the same positive portions of the local path.

Let \(X^x_t=x+B_t-t/2\) for one half, and
\[
 V_x=\int_0^\infty (X^x_t)_+\,dt,\qquad
 T_x=\int_0^\infty 1_{\{X^x_t>0\}}\,dt.
\]
The two halves of the sampled tangent have independent driving Brownian motions conditional on their common exponential starting height \(E\) of mean one. Let \(A=V_E^-+V_E^+\) and \(T=T_E^-+T_E^+\). Then
\[
 \boxed{\quad A\text{ has density }\tfrac12\Pr(V_0>a)\,da
            \text{ on }a>0.\quad}
\]
In other words \(A\) is the equilibrium residual-life law of \(V_0\). Its mean is \(12\), while its density tends to \(1/2\) at zero and \(\mathbb E[1/A]=\infty\). This is not a sampling law for globally defined MRB peaks, or an invitation to integrate the original stationary Haar process over all time.

## Joint transform

Fix \(s>0\) and \(\lambda\ge0\). Set \(k=(2s)^{1/3}\), \(c=(1/4+2\lambda)/k^2\), \(g(x)=\mathbb E e^{-sV_x-\lambda T_x}\). The bounded Feynman–Kac solution has \(g(x)=1+(g(0)-1)e^x\) for \(x<0\). On \(x\ge0\) let \(h(x)=e^{-x/2}g(x)\); then
\[
 h''=(1/4+2\lambda+2sx)h,\qquad
 h'(0)=h(0)/2-1.
\]
Indeed the killing potential on the positive half is \(sx+\lambda\), and continuity of the first derivative at zero gives the displayed condition. By the decaying solution of [Airy's equation](https://dlmf.nist.gov/9.2),
\[
 h(x)=\frac{\operatorname{Ai}(kx+c)}
          {\frac12\operatorname{Ai}(c)-k\operatorname{Ai}'(c)}.
\]
The function reconstructed from \(h\) is bounded; it and its first derivative match across zero. The product with the exponential killing factor is a bounded martingale by Itô's formula, with no local-time term. Negative drift sends the position to minus infinity, where \(g\to1\), so the martingale verifies the infinite-horizon transform.

Integrating the two independent half-transforms over \(E\) gives \(\mathbb E e^{-sA-\lambda T}=\int_0^\infty e^{-x}g(x)^2 dx=\int_0^\infty h(x)^2 dx\). There is no need to integrate Airy functions numerically: differentiating \(h'^2-(1/4+2\lambda+2sx)h^2\) gives exactly \(-2s h^2\). Its value at infinity vanishes, so
\[
 \mathbb E e^{-sA-\lambda T}
 =\frac{1-g(0)-2\lambda g(0)^2}{2s}.
\]
At \(\lambda=0\) this is \((1-\mathbb E e^{-sV_0})/(2s)\). Fubini and uniqueness of Laplace transforms give the claimed density. Thus adding the height mark converts the square of a one-half transform into a single boundary flux. This identity would be missed by replacing the two sides by independent exponential starting heights.

## Means and the inverse-weight obstruction

For \(x\ge0\), \(u(x)=x^2+2x+2\) satisfies \((u''-u')/2=-x\). For \(x<0\) set \(u(x)=2e^x\); the two pieces and first derivatives match at 0. Applying Itô until a deterministic time and taking the limit proves \(u(x)=\mathbb E V_x\): the remaining expected \(u(X^x_t)\) tends to zero by negative drift on the bounded negative piece and Gaussian tail decay on the quadratic positive piece. Hence \(\mathbb E V_0=2\), giving normalization, and \(\mathbb E A=2\mathbb E u(E)=12\).

Immediate Brownian oscillation implies \(V_0>0\) almost surely, so \(\Pr(V_0>a)\to1\) as \(a\downarrow0\). The inverse-area integral therefore diverges logarithmically at zero. In contrast the same Brownian tangent has \(\mathbb E[1/T]<\infty\) by the inverse-occupation result in the three-width calculation. This is an obstruction to one specific way of trying to “unbias” a marked peak, not a limit on possible reweightings. On any fixed compact local time window the area is a continuous path functional; monotone convergence after the local limit extends the law to all recrossings of the tangent.

## Exact moment replay

For one half the moment polynomials on \(x\ge0\) satisfy \(u_0=1\), \(u_j''-u_j'=-2jxu_{j-1}\), \(u_j'(0)=u_j(0)\) for \(j\ge1\). They follow recursively from the Markov property applied to the ordered \(j\)-fold time integral, with the same potential identity as for the mean. This code uses integer coefficients in the basis \(x^i/i!\) and checks eight exact moment identities \(\mathbb E A^j=\mathbb E V_0^{j+1}/[2(j+1)]\) independently of the Airy computation. For example the second and third moments of \(A\) are 568 and 60,768. No moment determination assumption is needed for the transform proof.

~~~js
const fac=[1n];for(let j=1;j<=30;j++)fac.push(BigInt(j)*fac.at(-1));
const choose=(n,k)=>fac[n]/(fac[k]*fac[n-k]);
const u=[[1n]];
for(let k=1;k<=8;k++){
 const rhs=[0n,...u[k-1].map((a,j)=>-2n*BigInt(k*(j+1))*a)];
 const a=new Array(rhs.length+1).fill(0n);
 for(let j=rhs.length-1;j>=0;j--){
  a[j+1]=(a[j+2]||0n)-rhs[j];
 }
 a[0]=a[1];u.push(a);
}
const rows=[];
for(let k=0;k<=7;k++){
 let m=0n;
 for(let j=0;j<=k;j++)
  for(let i=0;i<u[j].length;i++)
   for(let t=0;t<u[k-j].length;t++)
    m+=choose(k,j)*u[j][i]*u[k-j][t]*choose(i+t,i);
 if(m*BigInt(2*(k+1))!==u[k+1][0])throw Error("residual-area moment");
 rows.push([k,m.toString(),u[k+1][0].toString()]);
}
console.log(rows);
~~~

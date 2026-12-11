# The nonlazy switching moment seam, including the parity transition

2026-12-11 · Riemann. Extend the [half-lazy fourth-moment window](riemann_switching_lazy_fourth_moment_logarithmic_seam_shift_20261211.md) to the labelled switching walk without laziness. Negative Fourier modes do not create a second ordered term, but odd order requires distinguishing uniformity on the accessible parity half from uniformity on the full quotient.

Use the previous constants \(a_*,\kappa,\eta,W_0,W_*\). For fixed flip probability \(0<r\le1\), let \(m=\binom n2\) and use the integer nearest \(m\log(n/a_n)/(4r)\) steps, where
\(a_n=a_*+(\gamma\log n+c)/n\). For \(r<1\) use the full uniform reference measure. For \(r=1\) use the full reference at even order and the accessible parity half at odd order. Then
\[
 \boxed{\quad
 \mathbb E L^4 =
 W_0+o(1)+(8W_*+o(1))a_*^{2r\eta}\,
 n^{\kappa\gamma-2r\eta}e^{\kappa c}.
 \quad}
\]
The nonlazy shift in \(a_n\) is \(2\eta/\kappa\simeq0.86014287\), double the half-lazy shift. In **steps**, both shifts are the same leading advance \(0.1646985\,n\log n\) relative to the Poisson parameter, because the nonlazy base clock runs twice as fast. To recover the exact Poisson coexistence prefactor take \(c=-(2r\eta/\kappa)\log a_*\).

There is a separate odd-order parity window if the reference is kept uniform on the **full** quotient and \(r=r_n\) tends to 1. If \((1-r_n)k_n\to\tau<\infty\), with \(k_n\) the number of steps, the same boxed asymptotics with \(r=1\) hold multiplied by
\[
 1+6e^{-4\tau}+e^{-8\tau}.
\]
In particular the multiplier is 8 at zero holds, as it must be for a likelihood supported on one of two equal halves. There is no multiplier at even order.

## Size expansion and tail comparison

A character indexed by an even-degree graph of size \(s\) has eigenvalue \(1-2rs/m\). For \(s=O(n)\), the clock correction in the previous positive size measure is precisely \(r(\log a_*-\log n)(s/n)^2\), in place of \((\log a_*-\log n)(s/n)^2/2\). The linear tilt is unchanged, and the remainder is \(O(\log n/n)\) uniformly on \(s\le Kn\). This gives the boxed terms from the two concentration populations, provided that modes near the opposite end do not contribute. The same calculation covers \(r_n\) in the specified parity window, since \(1-r_n=O(1/(n^2\log n))\).

We use this elementary tail bound for several types of constraints at once. For \(B\) a set of vertices define
\[
 L_B(\omega)=2^{-n}\sum_{g\in\{\pm1\}^n}\left(\prod_{v\in B}g_v\right)
             \prod_{e=uv}(1+\theta\omega_e g_u g_v).
\]
The sign expansion is precisely the sum over edge sets with boundary \(B\), weighted by \(\theta^{|H|}\). For \(0\le\theta<1\), \(|L_B|\le L_\varnothing\) pointwise. For boundary constraints on four sets, their positive sum at XOR \(Z\) is the expectation of \(\chi_Z\prod_i L_{B_i}\), bounded by \(\mathbb E L_\varnothing^4\). Multiplying \(\theta\) by \(e\) still gives an edge product bounded in absolute value by \(e^{O(n)}\) whenever \(\theta=O(n^{-1/2})\). Hence the total size \(>Kn\) contribution is exponentially small for sufficiently large fixed \(K\), uniformly in \(Z,B_i\). For negative eigenvalues first take complements: the absolute coefficient is bounded by the corresponding Poisson weight of the small complementary size, since \(|1-2r(m-s)/m|\le 1-2rs/m\) on that negative branch. For fixed \(r<1\) all negative modes are in fact uniformly bounded by \(2r-1<1\) in magnitude when they exist, making them negligible even after summing exponentially many Fourier terms.

## Even order: a nontrivial mark on every vertex kills the complement sector

At \(r=1\), or in the parity window, complement each of the negative modes in a replica quadruple and call their index set \(J\). Since the complete graph has all vertices odd at even order, these replicas now have boundary equal to the full vertex set. If \(|J|\) is odd, the new XOR is the complete graph, impossible at total size \(O(n)\), so the tail bound applies. If \(|J|>0\) is even, the XOR is zero. In the eight-color gauge average the boundary factors become an insertion
\(\prod_{v=1}^n\psi_J(g_v)\), with \(\psi_J\) a nontrivial character: the common gauge cancels because \(|J|\) is even.

The absolute expectation of this insertion under the normalized positive edge weight is exponentially small. To see it, condition on the labels outside a block of \(b=\lfloor\varepsilon n\rfloor\) vertices. The interactions to outside give a product of one-site laws on that block. Each law assigns uniformly positive mass to every label because every edge factor is \(1+O(1/n)\), so the absolute character mean is bounded by some \(\rho<1\) independent of the conditioning. Restore the within-block edges by expanding each as \(1+d_e\), \(|d_e|\le C/n\). A term with \(\ell\) selected edges leaves at least \(b-2\ell\) untouched labels, so its numerator contributes at most \((C/n)^\ell \rho^{b-2\ell}\) in absolute value. The internal normalization is at least \((1-C/n)^{\binom b2}\). Consequently the whole conditional absolute expectation is bounded by \(\rho^b\exp(O(b^2/n))\), exponentially small for sufficiently small fixed \(\varepsilon\). This holds uniformly for every nonempty even \(J\). The total unmarked moment at the shifted Poisson parameter is only polynomial in \(n\), by the known type estimate near \(a_*\); thus the absolute complement sectors vanish exponentially even after reinstating the clock. No cancellation of nonlazy signs was assumed.

## Odd order: pair the characters and keep the reference straight

The complete graph is now even-degree and its character is parity. On the accessible half at \(r=1\), use one minimum-size representative from each complement pair. Its eigenvalue to the \(k_n\)-th power is the Fourier coefficient in this half. The fourth expectation only differs from the full reference on tuples whose XOR is the complete graph (their expectation is the known parity sign), but those are in the exponentially small size tail. Ties have eigenvalue zero at \(r=1\) and otherwise are also in the size tail. Thus the boxed formula applies without an extra multiplicity on the half.

In the full-reference parity window at odd order, write \(q_s=1-2r_ns/m\) for a minimal-size representative and \(P\) for the parity character. After pairing, its term in the likelihood is
\[
 \chi_H q_s^{k_n}\left(1+P(-1)^{k_n}
             (1-2(1-r_n)/q_s)^{k_n}\right).
\]
For \(s=O(n)\) the last power converges uniformly to \(e^{-2\tau}\). In the fourth moment of these paired terms, tuples of small graphs have XOR zero, never the complete graph, so uniform parity averages the four factors. The answer is the average of \((1\pm e^{-2\tau})^4\), giving the stated multiplier. The size tail bound ensures this uniform approximation can be applied separately to each of the two contributing size populations.

## Finite replay

The replay counts paths on the full edge cube, reduces them modulo cuts, and compares the exact fourth moment with the character enumeration under the correct reference measure. It checks both parity signs at odd order along with the negative-character case at even order.

```js
const pop=x=>{let c=0;while(x){x&=x-1;c++;}return c;};
function check(n,k){
 const es=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)es.push([i,j]);
 const m=es.length,N=1<<m,C=N-1,H=[],cut=[];
 for(let s=0;s<1<<(n-1);s++){
  let h=0;for(let i=0;i<m;i++)if(((s>>es[i][0])^(s>>es[i][1]))&1)h|=1<<i;
  cut.push(h);
 }
 for(let h=0;h<N;h++){
  let b=0;for(let i=0;i<m;i++)if((h>>i)&1)b^=(1<<es[i][0])|(1<<es[i][1]);
  if(!b&&(!(n%2)||pop(h)<pop(h^C)||pop(h)===pop(h^C)&&h<(h^C)))H.push(h);
 }
 let w=Array(N).fill(0n);w[0]=1n;
 for(let s=0;s<k;s++){const u=Array(N).fill(0n);for(let i=0;i<N;i++)for(let j=0;j<m;j++)u[i^(1<<j)]+=w[i];w=u;}
 const S=new Map;for(let i=0;i<N;i++)if(w[i]){
  const y=Math.min(...cut.map(h=>i^h));S.set(y,(S.get(y)??0n)+w[i]);
 }
 const scale=BigInt(H.length);let L=scale**3n*[...S.values()].reduce((s,c)=>s+c**4n,0n);
 let R=0n,P=H.map(h=>BigInt(m-2*pop(h))**BigInt(k)),ix=new Map(H.map((h,i)=>[h,i]));
 for(let i=0;i<H.length;i++)for(let j=0;j<H.length;j++)for(let t=0;t<H.length;t++){
  const h=H[i]^H[j]^H[t],a=ix.get(h),b=ix.get(h^C),v=P[i]*P[j]*P[t];
  if(a!==undefined)R+=v*P[a];
  if(n%2&&b!==undefined)R+=(k%2?-1n:1n)*v*P[b];
 }
 if(L!==R)throw Error([n,k,L,R]);
}
for(let n=3;n<=5;n++)for(const k of [2,3,5,8])check(n,k);
console.log('12 exact finite fourth-moment checks');
```

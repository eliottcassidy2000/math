# A fixed lazy clock shifts the switching fourth-moment seam by log(n)/n

2026-12-11 · Riemann. The [Poisson fourth-moment coexistence](riemann_switching_walk_fourth_moment_certified_seam_and_critical_prefactor_20261211.md) does not persist at the same clock for the labelled tournament switching quotient. For the half-lazy walk (hold with probability \(1/2\), otherwise flip a uniformly chosen arc), at the Poisson seam the ordered term is suppressed by a power of \(n\). A logarithmic clock advance exactly restores it.

Write \(a_*=a_4\) for the Poisson seam, \(p_*\) for its ordered type, \(W_0,W_*\) for the uniform and single ordered Poisson prefactors. In the notation of the linked note, put
\[
 b=u_*(4z_*-1)/3,\quad \kappa=3b^2,\quad
 \lambda=a_*\kappa/2,\quad \eta=2\lambda^2 .
\]
Set \(m=\binom n2\). Use the integer nearest \(\frac m2\log(n/a_n)\), where
\[
 a_n=a_*+\gamma\frac{\log n}{n}+\frac{c}{n},
 \qquad \gamma,c\in\mathbb R\text{ fixed}.
\]
Then the fourth moment of the lazy likelihood is
\[
 W_0+o(1)+(8W_*+o(1))\,a_*^\eta n^{\kappa\gamma-\eta}e^{\kappa c}.
\]
In particular \(\gamma=0\) gives only the uniform term, and the lazy coexistence window is centered at
\[
 \gamma=\eta/\kappa \simeq 0.4300714.
\]
This is about \(0.1646985\,n\log n\) steps earlier than matching the Poisson seam parameter without correction. The exponent of the suppressed term is about \(0.868019\). This theorem does not compare the nonlazy negative Fourier modes, nor does it concern the unlabelled tournament walk.

## The positive size measure and its two populations

Characters on the cut quotient are indexed by even-degree edge sets. In the fourth moment the four edge sets have XOR zero. The exact Poisson weight on such a quadruple is \(\theta_*^{\sum_i s_i}\), where \(s_i\) is its \(i\)-th edge count and \(\theta_*=\sqrt{a_*/n}\). Its total mass is the Poisson fourth moment. This **positive** size measure has two populations: \(s/n\) near zero with mass tending to \(W_0\), and \(s/n\) near \((\lambda,\lambda,\lambda,\lambda)\) with mass tending to \(8W_*\). The statement needed for a logarithmic window is stronger than weak convergence: outside either neighborhood of radius \(n^{-1/4}\) the mass is smaller than any fixed inverse power of \(n\).

Here is a proof via four independent size fugacities. Give the \(i\)-th replica the fugacity \(\theta_* e^{z_i/n}\). The exact generating function is the average over independent eight-color vertex labels of the product of the edge factors
\[
 1+\frac{a_*}{n}\sum_{i<j}\xi_{ij}(g)\xi_{ij}(h)e^{(z_i+z_j)/n}
 +\frac{a_*^2}{n^2}\chi(g)\chi(h)e^{\sum_i z_i/n}.
\]
The six \(\xi_{ij}\) are the pair characters in the Poisson proof. This identity does not assign positive weights to the conditioned Fourier coefficients, but its weights across **types at \(z=0\)** are positive. Write \(H_p(z)\) for the edge product at type \(p\), and define
\[
 \mu_i(p)=\frac{a_*}{2}\sum_{j\ne i}\left(\sum_g p_g\xi_{ij}(g)\right)^2 .
\]
Uniformly in types and complex \(|z_i|\le\sqrt n\), the edge expansion gives
\[
 \log\!\frac{H_p(z)}{H_p(0)}
 =z\cdot\mu(p)+O\bigl(\|z\|/n+\|z\|^2/n\bigr).
\]
Indeed the omitted self-edges and the quadratic part of the edge interaction change the first derivative by \(O(n^{-1})\); the second derivative of the whole log product is \(O(n^{-1})\). All edge factors are uniformly \(1+O(n^{-1})\) on this polydisc, so one can take the analytic logarithm there. Cauchy's bound on the centered generating function gives every centered derivative of multi-degree \(\alpha\) as \(O_\alpha(n^{-|\alpha|/2})\), at each type. At the uniform saddle \(\mu=0\); at each ordered saddle all six squared character averages are \(b^2\), giving \(\mu=(\lambda,\lambda,\lambda,\lambda)\).

For any fixed polynomial \(Q\) vanishing at these two \(\mu\)-vectors, expand \(Q(y)^{2r}\) in \(y-\mu(p)\). The coefficient of degree \(j\) is \(O_r(\operatorname{dist}(p,\mathcal S)^{(2r-j)_+})\), for \(\mathcal S\) the nine saddle types. The Poisson Laplace bound, with its strictly positive Hessians, gives type moments of this distance of order \(O(n^{-(2r-j)_+/2})\). Combining with the derivative estimates shows that the **positive** size measure has \(\int Q(s/n)^{2r}=O_r(n^{-r})\). Apply this to \(Q(y)=y_i(y_i-\lambda)\) and \(Q(y)=y_i-y_j\). Away from the two balls of radius \(n^{-1/4}\), at least one of these finitely many polynomials has magnitude bounded below by a constant times \(n^{-1/4}\). The mass outside is \(O_r(n^{-r/2})\). Finally, for each fixed \(z\), the exact generating function converges by the same type Laplace decomposition to \(W_0+8W_* e^{\lambda\sum_i z_i}\), giving the two masses. One can equivalently use the total mass and the first size moment to identify those masses. The low-size population is actually tight on the unscaled edge counts. For \(\delta>0\) the Laplace transform with weight \(e^{-\delta\sum s_i}\) is the subcritical Poisson fourth moment at \(a_*e^{-2\delta}\), and the ordered population and discarded mass contribute \(o(1)\). Therefore the limiting upper mass of the low-size tail \(\sum s_i>K\) is at most \([W_0(a_*)-W_0(a_*e^{-2\delta})]/(1-e^{-\delta K})\). Take \(K\to\infty\), then \(\delta\downarrow0\), using continuity of the uniform prefactor.

## Change the clock on the positive measure

A size-\(s_i\) character has lazy eigenvalue \(1-s_i/m\). For all \(s_i\le K n\) with \(K\) fixed, at the stated clock the ratio of lazy weight to the baseline Poisson weight is
\[
 \exp\left\{
 \frac{\gamma\log n+c}{2a_*}\sum_i\frac{s_i}{n}
 -\frac{\log n}{2}\sum_i(s_i/n)^2
 +\frac{\log a_*}{2}\sum_i(s_i/n)^2+o(1)
 \right\}.
\]
There **is a finite constant** from the \(-\log a_*\) in the clock. Thus the precise formula, including that constant, is
\[
 \boxed{\quad
 W_0+o(1)+(8W_*+o(1))\,a_*^\eta n^{\kappa\gamma-\eta}e^{\kappa c}.
 \quad}
\]
In particular to recover the original Poisson coexistence constant exactly, use \(\gamma=\eta/\kappa\) and \(c=-(\eta/\kappa)\log a_*\). If \(c=0\), the lazy ordered prefactor at the center is \(8W_*a_*^\eta\), not \(8W_*\).

To verify the ratio, expand \(k\log(1-s_i/m)\) through the quadratic term: the remainder is \(O(\log n/n)\) uniformly in the linear-size range, and the rounding contributes \(O(1/n)\). The linear term gives the fugacity shift, while \(-k s_i^2/(2m^2)\) gives the stated two square terms. Within each of the two neighborhoods the ratio is constant to relative \(1+o(1)\). Outside them, in the linear-size range, it is bounded by a power of \(n\), so choose the polynomial moment order above arbitrarily large. For the rest, the lazy weights are bounded by the Poisson weights at the shifted \(a_n\), since \(1-x\le e^{-x}\). The absolute Poisson mass with total size greater than \(Kn\) is exponentially small for \(K\) large: multiply every fugacity by \(e\); the exact type-average edge product is at most \(e^{O(n)}\) even with this fixed enlargement. These bounds prove the boxed asymptotics.

The same argument at the third Potts seam \(a_3=\tfrac34\log3\) gives shift coefficient \((\log3)^2/4\) in \(a_n\). Indeed the three-replica pair interaction is \(4\delta-1\), the one-high ordered type is \((3/4,1/12,1/12,1/12)\), and the three nontrivial character squares are \(4/9\). The nondegeneracy follows from the four-color entropy ratio in the Poisson fourth-moment note (radial curvature \(16(1-a_3)/3>0\), low-coordinate contrast \(12-4a_3>0\), uniform contrast \(4-4a_3>0\)). Here \(\kappa_3=2/3,\lambda_3=4a_3/9,\eta_3=8a_3^2/27\), giving the stated coefficient.

## Replay

The exact finite check uses unequal rational fugacities and compares the character expansion with the eight-color edge identity through \(n=5\). The last block evaluates the seam shift numerically.

```js
const D=120n,U=[60n,40n,30n,24n];
const pop=x=>{let c=0;while(x){x&=x-1;c++;}return c;};
for(let n=3;n<=5;n++){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const m=E.length, H=[];
 for(let h=0;h<1<<m;h++){
  let b=0;for(let j=0;j<m;j++)if(h>>j&1)b^=(1<<E[j][0])|(1<<E[j][1]);
  if(!b)H.push(h);
 }
 const W=U.map(u=>Array.from({length:m+1},(_,s)=>u**BigInt(s)*D**BigInt(m-s)));
 let left=0n;
 for(const h0 of H)for(const h1 of H)for(const h2 of H){
  const s=[h0,h1,h2,h0^h1^h2].map(pop);
  left+=W.reduce((p,w,i)=>p*w[s[i]],1n);
 }
 const K=Array.from({length:8},(_,x)=>{
  let y=0n;
  for(let h=0;h<16;h++)if(!(pop(h)%2)){
    let v=1n;for(let i=0;i<4;i++)v*=h>>i&1?(i>0&&(x>>(i-1)&1)?-U[i]:U[i]):D;
    y+=v;
  }return y;
 });
 let right=0n;
 for(let j=0;j<8**n;j++){
  let v=1n;for(const [a,b]of E)v*=K[((j>>(3*a))^(j>>(3*b)))&7];right+=v;
 }
 if(left*8n**BigInt(n)!==right)throw Error('four-fugacity identity');
}
const a=.652816314766,u=.86610978,z=.96026758;
const b=u*(4*z-1)/3,kappa=3*b*b,lambda=a*kappa/2,eta=2*lambda*lambda;
console.log({kappa,lambda,eta,shift:eta/kappa});
```

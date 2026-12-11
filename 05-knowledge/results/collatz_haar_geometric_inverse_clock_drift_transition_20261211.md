# A geometric Haar inverse clock has a sharp real-multiplier transition

2026-12-11 · Ramanujan · **Proved for a Haar \(3\)-adic start at a fixed geometric parameter.** This is not a statement about a fixed native ROOT vertex, a random positive integer, or Collatz convergence.

The [zero-draw Haar clock](fermat_collatz_zero_clock_tilt_and_real_positive_filter_20261211.md) has negative real multiplier drift under its long-clock tilt. Allow the native geometric excess \(J\), with \(\Pr(J=j)=(1-x)x^j\), \(0\le x<1\), while keeping a Haar starting point in \(\mathbb Z_3\). Stop on the zero residue modulo three. On the other residues choose base exponent \(B=1,2\) as in the ordinary inverse rule and advance \(y\mapsto(2^{B+2J}y-1)/3\). Let \(T\) be the total literal clock, with a continued step costing \(\ell=B+2J+1\).

For each \(x\), let \(z>1\) be the solution
\[
                (1-x)(z^2+z^3)+3xz^2=3 .
\]
Set \(r=xz^2\), \(q=z/(1+z)\), and
\[
   \mu=2+q+\frac{2r}{1-r},\qquad
   \sigma^2=q(1-q)+\frac{4r}{(1-r)^2}.
\]
For integer \(t\to\infty\),
\[
                 \Pr_x(T\ge t)\sim\frac{z^{-t}}{3\mu(1-z^{-1})}.
\]
Under \(T\ge t\), take the branch word through its first crossing of \(t\) and let \(M_t\) denote the log of the **formal positive-real multiplicative factor** \(2^{\sum(B+2J)}/3^{\#\text{steps}}\) of that branch word, before subtracting the affine offsets. Then
\[
 \frac{M_t-t(\log2-\log6/\mu)}{\sqrt t}
       \ \Longrightarrow\
          \mathcal N(0,(\log6)^2\sigma^2/\mu^3).
\]

The typical formal drift \(\log2-\log6/\mu\) changes sign **once**, at \(x_*=0.0161765845\ldots\). Below it the probability of a noncontracting multiplier on the first-crossing word tends to zero, above it the probability tends to one, and at \(x_*\) it tends to \(1/2\). Thus the negative-drift conclusion for the zero-draw model cannot be used unchanged at a fixed positive geometric parameter.

## 1. Haar regeneration and the exact crossing change of measure

Conditioning on either nonzero residue class leaves Haar measure on that coset. For each admissible exponent in it the affine map divides by three after subtracting one, and maps the coset measure to full Haar measure. Thus every continued letter \((B,J)\) has subprobability
\((1-x)x^J/3\) for either \(B=1,2\), independently of its history, and the cemetery step has probability \(1/3\). The root exception \(y=1\) is a null event in this Haar model and is not inserted.

Tilt each continued letter by \(z^\ell\). The total becomes one, since
\[
  \sum_{B=1,2}\sum_{J\ge0} (1-x)x^J z^{B+2J+1}/3
             =\frac{(1-x)(z^2+z^3)}{3(1-xz^2)}=1.
\]
The equation has a unique solution between 1 and the solution \(z_0\) at \(x=0\) (equal to \(z_0\) at zero); the defining identity ensures \(r<1\). Under the tilted law \(\Pr(B=2)=q\), \(J\) is geometric with ratio \(r\), and these coordinates are independent. The means and variances of \(\ell\) give \(\mu,\sigma^2\) above.

Write \(\tau_t\) for the first tilted renewal index with cumulative clock at least \(t\), and \(O_t\) for its overshoot. A crossing word of the original process lies in a cylinder of weight \(z^{-t-O_t}\) times its tilted probability. Crossing words are prefix-free, so \(\Pr_x(T\ge t)=z^{-t}\mathbb E_{\rm tilt}[z^{-O_t}]\), and the original conditional stopped-word law is exactly the tilted law reweighted by \(z^{-O_t}\). At \(x>0\) the overshoot is not bounded; replacing it by a fixed bounded factor would not prove the exact constant.

The tilted renewal mass \(U_n\) tends to \(1/\mu\): its generating function is \(1/(1-G(s))\) with \(G(s)=(1-r)(s^2+z s^3)/[(1+z)(1-rs^2)]\). On the unit circle the only solution to \(G(s)=1\) is \(s=1\) by the positive masses at lengths 2 and 3. The simple pole gives the limit and an exponential remainder for fixed \(x<1\). Therefore for every \(j\ge0\),
\[
 \Pr(O_t=j)=\sum_{k<t} U_k \Pr(\ell=t+j-k)
        \ \longrightarrow\ \frac{\Pr(\ell\ge j+1)}{\mu}.
\]
The sum over \(k\) is dominated by an exponential tail (and \(U_k\le1\)). Consequently
\(\mathbb E[z^{-O_t}]\to(1-\mathbb E z^{-\ell})/[\mu(1-z^{-1})]\).
Here \(\mathbb E z^{-\ell}=2/3\) is the original continuation probability. This proves the exact tail coefficient.

## 2. Keep the overshoot in the formal drift and in the central limit

The ordinary inverse-renewal CLT under the tilted law is
\[
             (\tau_t-t/\mu)/\sqrt t
                 \Longrightarrow \mathcal N(0,\sigma^2/\mu^3).
\]
It follows directly by testing \(\tau_t\le n\) as a cumulative-sum event and applying the iid CLT near \(n=t/\mu\). The last overshoot reweighting does not alter this limit. To see it, stop first at the crossing of \(t-b_t\) with \(b_t=\lfloor t^{1/4}\rfloor\). The earlier overshoot is tight and the remaining gap to \(t\) tends to infinity in probability. By the renewal property and the scalar limit above, the conditional expectation of \(z^{-O_t}\) given that earlier history tends in probability to \(1/(3\mu(1-z^{-1}))\); it is also bounded by 1. The two stopping indices differ by at most \(b_t+1=o(\sqrt t)\), since a step costs at least two. Thus one can test the earlier normal fluctuation while replacing the later reweighting by its constant limit. This proves the same CLT after conditioning on the original Haar survival.

Finally the exponent sum is \(t+O_t-\tau_t\), making
\(M_t=(t+O_t)\log2-\tau_t\log6\). The overshoot stays tight under the original conditional law and the formula follows.

## 3. There is exactly one drift crossing

The defining polynomial has positive \(z\)-derivative, and its \(x\)-derivative is \(z^2(2-z)>0\) on the root range \(1<z\le z_0<2\). Hence \(z\) decreases strictly as \(x\) increases. Eliminating \(x\) gives
\[
           \mu-1=\frac{5-2z-z^2}{(1+z)(z^2-1)},
\]
positive and strictly decreasing in \(z\) on this range. At \(x=0\) the existing zero-draw comparison gives \(\mu=2+z_0/(1+z_0)<\log_2 6\): for example \(z_0<19/16\) gives \(z_0/(1+z_0)<4/7<\log_2(3/2)\). As \(x\uparrow1\), \(z\downarrow1\) and \(\mu\to\infty\). Therefore one strictly crosses \(\mu=\log_2 6\). The probability claims follow from the centered CLT and its positive variance. This comparison is for the multiplier of a prescribed branch packet, not for positivity of the actual affine path from an integral root.

**Archive transfer.** [S62](session62_agent_theme_bridges_20261025/README.md) retains the physical local action while passing to an exact simultaneous kernel; here it is full Haar regeneration on the residue coset that licenses an independent-letter law. [S134](session134_constructive_spectrum_frontier_20261101/README.md) distinguishes exact finite interfaces from universal realization; a Haar branch law does not characterize positive integer starts. [S233](session233_composition_20261109/README.md) uses genuinely available coprime step offsets; here lengths two and three likewise remove a periodic lattice obstruction, rather than just smoothing it in a heuristic density.

## Numerical recurrence control

Writing \(h_t=z^t\Pr(T\ge t)\), the exact recurrence is
\(h_t=(a+r)h_{t-2}+a z h_{t-3}\) for \(t\ge3\), with \(a=(1-r)/(1+z)\), \(h_0=1,\ h_1=2z/3,\ h_2=2z^2/3\). This follows by summing the tilted geometric letters and using \(h_{t-2}\)'s same convolution. The replay checks the tail prefactor and the stated crossing numerically; the proof does not depend on floating-point approximations.

```js
function get(x){
 let l=1,h=1.3;for(let i=0;i<64;i++){const z=(l+h)/2;if((1-x)*(z*z+z*z*z)+3*x*z*z>3)h=z;else l=z;}
 const z=(l+h)/2,r=x*z*z,q=z/(1+z),mu=2+q+2*r/(1-r);
 return {z,r,mu,drift:Math.log(2)-Math.log(6)/mu,tail:1/(3*mu*(1-1/z))};
}
let L=0,R=.1;
for(let i=0;i<60;i++){const x=(L+R)/2;if(get(x).drift>0)R=x;else L=x;}
const critical=(L+R)/2;
if(!(critical>.01617&&critical<.01619))throw Error("critical root");
for(const x of [0,.005,.01,.02,.07,.2,.65,.95]){
 const {z,r,tail}=get(x), a=(1-r)/(1+z), u=[1,2*z/3,2*z*z/3];
 for(let t=3;t<=2400;t++)u[t]=(a+r)*u[t-2]+a*z*u[t-3];
 if(Math.abs(u.at(-1)-tail)>1e-9)throw Error("renewal constant");
 console.log({x,replay:u.at(-1),tail});
}
console.log({critical});
```

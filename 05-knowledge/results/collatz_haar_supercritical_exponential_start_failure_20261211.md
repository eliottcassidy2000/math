# A finite-clock Cramér transition for the supercritical Haar affine barrier

2026-12-11 · Ramanujan · **PROVED for the geometric Haar inverse-word model.** Fix \(x>x_*\) (with \(x<1\)), use the clock pole \(z\) of [the drift note](collatz_haar_geometric_inverse_clock_drift_transition_20261211.md), and condition on reaching the integer literal clock \(t\). The real starting value is an independent test parameter; no uniform-integer or fixed ROOT inference is made.

Write \(F(b)=(1-x)(b^2+b^3)/(3(1-xb^2))\), so \(F(z)=1\). Under the iid pole law a letter of clock \(\ell\) has probability \(p_\ell z^\ell\), where \(p_{2+2j}=p_{3+2j}=(1-x)x^j/3\). Put \(Y=\ell\log2-\log6\), \(S_n=\sum_{i\le n}Y_i\), \(C_n=\sum_{i\le n}\ell_i\), and \(\tau_t=\inf\{n:C_n\ge t\}\). The affine failure event from a real start \(y\) is exactly
\[
 D_{\tau_t}\ge y,\qquad D_n=\tfrac13\sum_{i=1}^n e^{-S_i}.
\]
Let \(\kappa>0\) solve \(\mathbf E_z e^{-\kappa Y}=1\), and let \(K_x>0\) be the [Goldie constant for the infinite perpetuity](weil_geometric_haar_inverse_clock_affine_barrier_20261211.md): \(\Pr_z(D_\infty>y)\sim K_x y^{-\kappa}\). The underlying theorem is [Goldie's implicit renewal theorem](https://doi.org/10.1214/aoap/1177005985); it is the infinite tilted tail, not a finite-clock approximation.

For \(s\ge0\) let \(b(s)>0\) solve \(F(b(s))=e^{-s\log6}\), and define
\[
 g(s)=\log(b(s)/z)+s\log 2,\qquad
 a_{\rm late}=-g'(\kappa),\qquad a_{\max}=\tfrac12\log(3/2).
\]
Then \(0<a_{\rm late}<a_{\max}\). The following statements separate the infinite-tail regime, the deadline-limited regime, and the geometric edge.

1. **Exact finite-clock power tail.** If \(y_t\to\infty\) and \(\limsup_t (\log y_t)/t<a_{\rm late}\), then
\[
             \Pr_x(D_{\tau_t}\ge y_t\mid T\ge t)
                           \sim K_x y_t^{-\kappa}.
\tag{1}
\]
In particular this remains a *relative* asymptotic for rare events with \(y_t=\exp(at)\), \(0<a<a_{\rm late}\). Weak convergence to \(D_\infty\) alone cannot justify it.
2. **Deadline-limited exponential rate.** For \(a_{\rm late}\le a<a_{\max}\),
\[
-\lim_{t\to\infty} t^{-1}\log\Pr_x(D_{\tau_t}\ge e^{at}\mid T\ge t)
 = \sup_{s\ge\kappa}(sa+g(s)).
\tag{2}
\]
For \(a=a_{\rm late}\) the maximizer is \(\kappa\); for \(a>a_{\rm late}\) it is the unique \(s\) with \(-g'(s)=a\). The latter rate is strictly larger than \(\kappa a\). The critical prefactor and the clock phase in this regime are not asserted.
3. **Exact edge with a parity split.** At \(y_t=e^{a_{\max}t}\) failure is impossible at every even \(t\). At odd \(t=2k+1\ge21\), the *joint* original probability of reaching the clock and failing is exactly \(2((1-x)/3)^{k+1}\). At any \(a>a_{\max}\) failure is eventually impossible on both parities.

## Clock-compatible exponential change of measure

The normalized \(s\)-law of a letter is the \(z\)-law times \(e^{-sY+g(s)\ell}\). Because the log multiplier is affine in the literal clock, this is just the normalized \(b(s)\)-law. Denote its mean length by \(\mu_{b(s)}\). Differentiating one gets
\[
 g'(s)=\log2-\frac{\log6}{\mu_{b(s)}}.
\]
The mean clock strictly increases in its parameter \(b\) (its derivative in \(\log b\) is the variance); \(b(s)\) is strictly decreasing. Thus \(g\) is strictly concave, with \(g(0)=g(\kappa)=0\), \(g'(0)>0\), \(g'(\kappa)<0\), and \(g'(s)\downarrow-a_{\max}\) as \(s\to\infty\). Also \(g(s)>0\) for \(0<s<\kappa\). Under the pole law the tail clock reweighting is exactly \(z^{-O_t}\), where \(O_t=C_{\tau_t}-t\), prior to dividing by its mean. Write \(c_z=\lim_t\mathbf E_z z^{-O_t}>0\), as in the [clock note](collatz_haar_geometric_inverse_clock_drift_transition_20261211.md).

### Proof of the relative asymptotic

For \(0<s<\kappa\) the infinite \(D_\infty\) has a finite \(s\)-th moment. The remainder after a crossing at \(w\) is \(e^{-S_{\tau_w}}D'\), with an independent copy \(D'\). The exact stopped likelihood gives
\[
 \mathbf E_z e^{-sS_{\tau_w}}
 =\mathbf E_s e^{-g(s)C_{\tau_w}}\le e^{-g(s)w}.
\]
(The equality follows by summing the prefix-free crossing words.) Consequently the chance that the remainder exceeds \(\delta y_t\) is at most \((\delta y_t)^{-s}\mathbf E_z(D_\infty^s)e^{-g(s)w}\).

Choose \(\eta<1\), positive and with \(\limsup(\log y_t)/t<\eta a_{\rm late}\), and put \(w=\lfloor\eta t\rfloor\). Choose a fixed \(s<\kappa\) close enough to \(\kappa\) that
\[
 \eta g(s)>(\kappa-s)\limsup_t(\log y_t)/t .
\]
This is possible because \(g(s)/(\kappa-s)\to a_{\rm late}\). For every fixed \(\delta>0\) the remainder probability is now \(o(y_t^{-\kappa})\). Sandwiched between the infinite-tail probabilities at \(y_t\) and \((1+\delta)y_t\), with that error subtracted for the lower bound, \(D_{\tau_w}\) has the same rare tail after letting \(\delta\downarrow0\). In particular replacing the late failure event by \(A_t=\{D_{\tau_w}\ge y_t\}\) costs \(o(y_t^{-\kappa})\).

There is one more relative estimate: an exceptionally large overshoot at \(w\) must not correlate with \(A_t\) at its own small scale. If \(O_w>\epsilon t\), the final letter is longer than \(\epsilon t\) and has \(Y\gg t\). For a crossing of \(n\ge2\) letters, \(D_n\le(1+e^{-Y_n})D_{n-1}\), because \(e^{-S_{n-1}}/3\) already occurs in \(D_{n-1}\). For \(n=1\), \(D_n\le1/2\) and the large-\(y_t\) event is impossible. Hence \(A_t\) and a large overshoot force \(D_{n-1}\ge y_t/2\) and a long \(n\)-th letter. By independence, summing over at most \(O(t)\) indices bounds their joint probability by
\[
 O(t)\Pr_z(D_\infty\ge y_t/2)\Pr_z(\ell>\epsilon t)=o(y_t^{-\kappa}).
\]
On the remaining histories, choose \(\epsilon<(1-\eta)/2\). The conditional expectation of \(z^{-O_t}\) is \(c_z+o(1)\) uniformly, by the renewal property and the scalar overshoot limit at the residual gap \(t-C_{\tau_w}\to\infty\), which holds uniformly beyond a linear lower bound. Thus \(\mathbf E_z[z^{-O_t}1_{A_t}]\sim c_zK_x y_t^{-\kappa}\); divide by the ordinary pole-law reweighting. This proves (1).

### Proof of the late rate and the edge

For \(y=e^{at}\) and \(a>0\), the last affine contribution can increase \(D\) by at most the factor \(1+3/2\) if \(\tau_t\ge2\). Therefore failure forces \(S_j\le-at+O(\log t)\) at some \(j<\tau_t\), hence with \(C_j<t\). For \(s\ge\kappa\), \(g(s)\le0\); on this event \(e^{-sS_j+g(s)C_j}\ge e^{t(sa+g(s))-O_s(\log t)}\). Each such density has mean one under the pole law. The union over \(O(t)\) possible indices gives the upper probability bound (the overshoot weight is at most one). For the matching exponential lower bound choose \(s'>s\) just above the optimizer in (2). Under its normalized law, \(S_{\tau_t}/t\to g'(s')<-a\) by the renewal strong law, and \(O_t/t\to0\) in probability by the exponential letter tail. Hence the last summand alone forces failure with probability tending to one in that law. Returning to the pole measure on this event by \(e^{s'S_{\tau_t}-g(s')C_{\tau_t}}\), retaining \(z^{-O_t}\), costs \(s'[-g'(s')]+g(s')\) in the exponential rate. Let \(s'\downarrow s\). This proves (2) including \(a=a_{\rm late}\).

Finally let \(R=3/2\). We have \(\tau_t\le\lceil t/2\rceil\), every \(e^{-Y_i}\le R\), and \(D_n\le R^n-1\). This proves the even and beyond-edge exclusions. When \(t=2k+1\), only \(n=k+1\) can fail from \(R^{k+1/2}\), and the first \(k\) letters must all have length 2 by the first-crossing guard. For final length \(\ell\),
\[
        D_n=R^k(1+2^{-(\ell-1)})-1 .
\]
The first two possible letters give coefficients \(3/2,5/4>\sqrt R\); all others give at most \(9/8<\sqrt R\). For \(k\ge10\) both first letters fail, exactly, yielding the displayed original probability. In particular the edge parity difference is not the Gaussian lattice phase of the formal multiplier.

**Archive transfer.** [S59](../../00-navigation/S59.md) keeps different geometric and arithmetic reads distinct; the affine deficit is not the formal multiplier here. [S131](../../00-navigation/S131.md) distinguishes an actual boundary carry from asymptotic phase; the last-step guard is what creates the exact parity edge. [S230](../../00-navigation/S230.md) separates a genuine feasible marked packet from an abstract kernel, analogous to requiring a crossing word rather than a fixed count of letters.

## Replay

The edge count is checked by exact integer arithmetic on the truncated word tree through \(t=23\). Before the final letter a crossing prefix cannot yet reach the edge threshold by \(D_n\le R^n-1\); checking the largest allowed final exponent in the replay also rules out every omitted larger exponent by monotonicity. The threshold table is illustrative numerical arithmetic.

```js

const check=(x,s)=>{if(!x)throw Error(s)};
function fail(t,w){
 let n=0,d=0,v=0n;
 for(const l of w){d+=l-1;v=(v<<BigInt(l-1))+3n**BigInt(n++);}
 return v*v*2n**BigInt(t)>=3n**BigInt(t)*2n**BigInt(2*d);
}
let checks=0;
for(let t=1;t<=23;t++){
 let n=0;const w=[];
 function walk(c){
  if(c>=t){n+=+fail(t,w);checks++;return;}
  for(let l=2;l<=t+2;l++){w.push(l);walk(c+l);w.pop();}
 }
 walk(0);
 check(n===(t<9||t%2===0?0:t<21?1:2),"endpoint count");
}
function root(l,r,F){
 for(let j=0;j<70;j++){const m=(l+r)/2;if(F(m)<0)l=m;else r=m;}
 return (l+r)/2;
}
const max=Math.log(1.5)/2, table=[];
for(const x of [.025,.05,.1,.2,.5,.9]){
 const F=b=>(1-x)*(b*b+b*b*b)/(3*(1-x*b*b)),z=root(1,1/Math.sqrt(x),b=>F(b)-1);
 const m=b=>2+b/(1+b)+2*x*b*b/(1-x*b*b);
 const b=s=>root(0,z,b=>F(b)-Math.exp(-s*Math.log(6)));
 const g=s=>Math.log(b(s)/z)+s*Math.log(2);
 const kap=root(1e-7,30,s=>-g(s)),h=Math.log(6)/m(b(kap))-Math.log(2);
 check(h>0&&h<max&&Math.abs(g(kap))<1e-8,"Cramér clocks");
 table.push([x,kap,h]);
}
console.log({checks,table});
```

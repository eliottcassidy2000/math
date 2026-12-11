# A Gaussian deadline at the critical Haar affine slope

2026-12-11 · Ramanujan · **PROVED for the supercritical geometric Haar inverse-word law**, at each fixed \(x>x_*\). This fills the missing critical prefactor between the [relative power-tail and edge theorem](collatz_haar_supercritical_exponential_start_failure_20261211.md) and the [strictly late periodic prefactor](collatz_haar_late_affine_failure_reversed_phase_20261211.md). The starting value is a real test parameter, not an assertion about integer Collatz or a native ROOT orbit.

Use the ordinary pole \(z\), length series \(F\), and exponent \(\kappa\) of the earlier transition theorem. Under the pole law \(\mathbf P_z\), a length \(\ell\) has probability \(p_\ell z^\ell\), with \(p_{2+2j}=p_{3+2j}=(1-x)x^j/3\). Write \(C_n=\sum_{i\le n}\ell_i\), \(X_n=n\log6-C_n\log2\), and
\[
 D_n=\tfrac13\sum_{j=1}^n e^{X_j},\qquad
 \tau_t=\inf\{n:C_n\ge t\},\qquad O_t=C_{\tau_t}-t .
\]
The infinite affine tail has constant \(K_x>0\): \(\mathbf P_z(D_\infty>y)\sim K_xy^{-\kappa}\). The tilted law \(\mathbf Q\) multiplies each pole-law letter probability by \(e^{\kappa(\log6-\ell\log2)}\). Let \(\mu,\sigma^2\) be its mean and variance of \(\ell\), and put
\[
 a=a_{\rm late}=\log6/\mu-\log2>0,\qquad
 v=(\log6)^2\sigma^2/\mu^3>0 .
\]
Then, for \(u_t=at+b\sqrt t+o(\sqrt t)\) with any real \(b\) and \(y_t=e^{u_t}\),
\[
 \boxed{\ \Pr_x(D_{\tau_t}\ge y_t\mid T\ge t)
   \sim K_x\,y_t^{-\kappa}\,\Phi(-b/\sqrt v).\ }
\]
Thus **exactly half the infinite-tail constant survives at the critical slope** \(y_t=e^{at}\). The leading correction throughout the square-root window is Gaussian, with no leading clock phase. The \(o(1)\) in the ratio to \(K_xy_t^{-\kappa}\) is uniform for \(b=(u_t-at)/\sqrt t\) in any compact interval. Also \(v=-g''(\kappa)\), where \(g\) is the clock cumulant in the preceding theorem. The final overshoot has its ordinary limiting law even after conditioning on failure in this window.

The first-passage Gaussian for a perpetuity measured in *number of affine letters* has precedents, notably [Buraczewski–Collamore–Damek–Zienkiewicz](https://arxiv.org/abs/1411.7693). Here the deadline uses the **literal clock**, whose increments are perfectly correlated with the log multiplier, and conditioning on clock survival also weights the crossing overshoot. The proof below handles both directly; in particular one cannot multiply a letter-count fluctuation by an independent average clock.

## 1. Stop below the barrier

Let \(h=t^{1/4}\), \(d=\lfloor t^{1/3}\rfloor\), and \(H=\inf\{n:X_n\ge u_t-h\}\). A positive jump is possible only at \(\ell=2\), and its size is \(\log(3/2)\), so \(0\le X_H-(u_t-h)\le \log(3/2)\) on a hit. If \(H\le \tau_q\) for \(q=t+o(\sqrt t)\), then
\[
 D_H/e^{u_t}=O(t e^{-h}),\qquad
 \eta_H=(e^{u_t}-D_H)e^{-X_H}=e^{h+O(1)}.
\]
The first statement follows from the pre-hit bound on every \(X_j\), the bounded crossing jump, and \(H\le\lceil q/2\rceil\). By the affine split, after \(H\) the remaining requirement is \(D'\ge\eta_H\) on a fresh pole-law word. At the stopping time the exact likelihood for switching back to \(\mathbf P_z\) is \(e^{-\kappa X_H}\). Goldie's tail, uniformly for the displayed \(\eta_H\), gives the cancellation
\[
 e^{-\kappa X_H}\mathbf P_z(D_\infty\ge\eta_H)
     =(1+o(1))K_x e^{-\kappa u_t}.
 \tag{1}
\]
The same asymptotic holds for either a strict or a weak threshold, by squeezing between fixed relative thresholds and sending their ratio to one.

For \(A_q=\{D_{\tau_q}\ge e^{u_t}\}\), failure forces \(H\le\tau_q\): otherwise even the sum of all \(\lceil q/2\rceil\) possible terms is \(o(e^{u_t})\). If the hit happens on the final letter, that letter has length two, so \(C_H\le q+1\). Thus using the infinite fresh word and (1) yields the upper bound
\[
 \mathbf P_z(A_q)\le (1+o(1)) K_x e^{-\kappa u_t}\mathbf Q(C_H\le q+1).
\]
For the lower bound keep \(C_H\le q-d\); the fresh word now has at least \(d\) literal ticks. Under \(\mathbf P_z\), its infinite deficit minus its deficit at residual clock \(r=q-C_H\) has \(s\)-th moment at most
\(\mathbf E_z[D_\infty^s]e^{-g(s)r}\) for fixed \(0<s<\kappa\). This is the exact stopped likelihood estimate from the [relative power-tail theorem](collatz_haar_supercritical_exponential_start_failure_20261211.md). For any fixed \(\epsilon>0\) the probability this remainder exceeds \(\epsilon\eta_H\) is \(o(\eta_H^{-\kappa})\), uniformly: \(g(s)>0\), \(r\ge d\), and \(h=o(d)\). Compare to the infinite tail at \((1+\epsilon)\eta_H\), then send \(\epsilon\downarrow0\). Consequently the lower bound has the same form with \(\mathbf Q(C_H\le q-d)\) in place of \(\mathbf Q(C_H\le q+1)\) in the limiting squeeze. All stopped likelihoods can be summed directly on prefix-free crossing words.

## 2. A stopped CLT in the literal clock

Under \(\mathbf Q\), the iid lengths have exponential tails and the walk \(X\) has positive mean \(a\mu\). The strong law gives \(H/t\to 1/\mu\). The centered stopped sum satisfies
\[
 \frac{C_H-\mu H}{\sqrt t}\ \Rightarrow\ N(0,\sigma^2/\mu).
\]
To see this, replace \(H\) by \(\lfloor t/\mu\rfloor\); on the event they are within \(\delta t\), Kolmogorov's maximal inequality on either deterministic block adjacent to \(\lfloor t/\mu\rfloor\) gives error \(O(\delta/\epsilon^2)\) for a discrepancy above \(\epsilon\sqrt t\). Let \(\delta\downarrow0\) and use the ordinary iid CLT. The exact relation
\[
 a C_H = X_H +(\log6/\mu)(C_H-\mu H)
\]
and bounded log overshoot show that \((C_H-t)/\sqrt t\Rightarrow N(b/a,v/a^2)\). Both cutoff probabilities in section 1 tend to \(\Phi(-b/\sqrt v)\), including when \(q=t-d\). Hence both unweighted probabilities, at \(q=t\) and \(q=t-d\), have the same asymptotic. The cumulant identity follows by differentiating \(g'(s)=\log2-\log6/\mu_{b(s)}\): the derivative of \(\mu_b\) with respect to \(\log b\) is the variance of the length and \((\log b(s))'=-\log6/\mu_{b(s)}\).

## 3. Relative decoupling of terminal overshoot

The original Haar law conditional on reaching \(t\) assigns weight \(z^{-O_t}/\mathbf E_z z^{-O_t}\) to the pole-law prefix. Since \(A_{t-d}\subseteq A_t\) and both have the same unweighted limit on the \(e^{-\kappa u_t}\) scale, their difference is negligible against any bounded weight.

On \(A_{t-d}\) the event \(O_{t-d}>d/2\) is likewise negligible on that scale. Indeed the last length must exceed \(d/2\); if it is the \(j\)-th letter, then \(D_j\le (1+e^{X_j-X_{j-1}})D_{j-1}\le 2D_{j-1}\) for large \(t\) and \(j\ge2\), and one letter alone cannot fail. By independence, union over at most \(t\) values of \(j\) costs \(O(t)\mathbf P_z(D_\infty\ge e^{u_t}/2)\mathbf P_z(\ell>d/2)=o(e^{-\kappa u_t})\). Otherwise the renewal gap from the crossing at \(t-d\) to \(t\) is at least \(d/2\). For any fixed bounded function \(f\), the conditional expected \(z^{-O_t}f(O_t)\) converges uniformly over those residual gaps to its ordinary renewal limit. This uses the span-one clock renewal law (lengths 2 and 3 both occur) and summability of the length tails. Take \(f=1\) and divide by the ordinary weight to obtain the theorem. Taking indicators of overshoot values gives the stated conditional overshoot law. Compact-uniform convergence follows by applying the proof along every sequence \(b_t\) in the compact interval with a convergent subsequence.

**Archive transfer.** [S57](../../00-navigation/S57.md) made endpoint and actual path tests separate; here \(X_H\) only selects a prefix and cannot replace affine failure. [S129](../../00-navigation/S129.md) keeps physical execution weights even when a projected grading is simpler; the log mark and literal clock must be read together. [S228](../../00-navigation/S228.md) uses a physical sidecar to decide a graft after splitting a tournament. Here \((D_H,X_H,C_H)\) is an exact split sidecar: just retaining \(C_H\) loses the residual test, but the tilt cancels the \(X_H\) dependence at leading order. These are methodological parallels, not an equivalence between tournaments and the Haar process.

**Next test.** Determine a relative matching range for \(b=b_t\to+\infty\), where \(\Phi(-b/\sqrt v)\) vanishes and cancellation on an absolute \(o(1)\) scale is insufficient. The periodic fixed-slope answer does not resolve that matching limit.

## Replay

The exact small replay checks the affine split, the likelihood, and the physical crossing guard on 29,523 words. For the exact likelihood arithmetic it uses a rational tilt diagnostic on the subalphabet \(\{2,3,4\}\), not a replacement for the Haar law. The separate numerical table checks the Haar parameter and the variance against the second derivative of the clock cumulant.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
const pn=[4n,3n,2n], qn=[8n,3n,1n]; // denominator 9 and 12
function read(w) {
  let C=0,e=0n,P=1n,D=0n,p=1n,q=1n;
  for(const L of w){
    C+=L; e+=BigInt(L-1); D=(D<<BigInt(L-1))+P; P*=3n;
    p*=pn[L-2]; q*=qn[L-2];
  }
  return {C,E:1n<<e,P,D,p,q};
}
let words=0,splits=0,hits=0;
function audit(w){
  const v=read(w);
  ok(v.p*v.P*12n**BigInt(w.length)===v.q*v.E*9n**BigInt(w.length),"likelihood");
  for(let j=0;j<=w.length;j++){
    const U=read(w.slice(0,j)),V=read(w.slice(j));
    ok(v.E===U.E*V.E&&v.D===U.D*V.E+U.P*V.D,"affine split");
    splits++;
  }
  for(const [n,d] of [[1n,1n],[7n,5n],[2n,1n],[7n,2n]]){
    for(let j=1;j<=w.length;j++){
      const H=read(w.slice(0,j));
      if(H.P*d<n*H.E)continue;
      ok(w[j-1]===2&&2n*d*H.P<=3n*n*H.E,"last letter and overshoot");
      if(j>1){
        const prev=read(w.slice(0,j-1));
        for(let t=prev.C+1;t<=H.C;t++)ok(H.C<=t+1,"literal crossing guard");
      }
      hits++;break;
    }
  }
  words++;
}
function visit(w){if(w.length)audit(w);if(w.length<9)for(let L=2;L<=4;L++)visit([...w,L]);}
visit([]);
function root(l,r,f){for(let i=0;i<80;i++){const m=(l+r)/2;if(f(m)<0)l=m;else r=m;}return (l+r)/2;}
const table=[];
for(const x of [.025,.05,.1,.2,.5,.9]){
  const F=b=>(1-x)*b*b*(1+b)/(3*(1-x*b*b)),z=root(0,1/Math.sqrt(x),b=>F(b)-1);
  const kap=root(1e-7,30,s=>F(z*2**(-s))*6**s<1?-1:1),b=z*2**(-kap);
  const u=x*b*b,p=b/(1+b),mu=2+p+2*u/(1-u),varL=p*(1-p)+4*u/(1-u)**2;
  const a=Math.log(6)/mu-Math.log(2),v=Math.log(6)**2*varL/mu**3;
  const g=s=>Math.log(root(0,z,j=>F(j)-6**(-s))/z)+s*Math.log(2);
  const d=1e-3;
  ok(a>0&&Math.abs(g(kap))<1e-10,"Cramer tilt");
  ok(Math.abs((g(kap+d)-2*g(kap)+g(kap-d))/d**2+v)<1e-7,"clock variance");
  table.push([x,kap,a,Math.sqrt(v)].map(y=>+y.toFixed(8)));
}
console.log({words,splits,hits,table});
```

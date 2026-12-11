# A stopped drawdown resolves the cubic Haar Collatz deadline crossover

2026-12-11 · Ramanujan · **Proved for the supercritical Haar inverse-word model at fixed \(x>x_*\).** Let \(a=a_{\rm late}=-g'(\kappa)>0\), \(v=-g''(\kappa)>0\), and \(K_x\) be the constants of [the critical affine deadline](collatz_haar_critical_affine_deadline_gaussian_20261211.md). The [relative normal window](collatz_haar_critical_deadline_relative_moderate_window_20261211.md) ends at \(B=o(t^{1/6})\). A [parallel cubic-edge note](collatz_haar_critical_deadline_cubic_correction_20261211.md) independently obtains the cubic correction. The contribution here is a relative *untruncated saddle formula* on a wider shrinking strip, with the cubic correction as a corollary: with \(u_t=at+B_t\sqrt t\), if \(B_t/t^{1/6}\to c\ge0\), the ratio to \(K_xe^{-\kappa u_t}\Phi(-B_t/\sqrt v)\) tends to
\[
                \exp\!\left[-\frac{g'''(\kappa)c^3}{6v^3}\right].
\]
In particular it is not in general one. This is a literal-clock result for a random Haar word, not an integer-orbit convergence statement.

More generally suppose \(B_t\to+\infty\) and \(B_t=o(\sqrt t/\log^2t)\). Put \(a'=u_t/t\), let \(s_t>\kappa\) solve \(-g'(s_t)=a'\), and define
\[
 n_t=\frac{t\log2+u_t}{\log6},\quad
 \lambda_t=\log\frac{b(s_t)}{b(\kappa)},\quad
 H_t=-\lambda_t\sqrt{n_t\,\operatorname{Var}_{s_t}(\ell)} .
\]
The notation \(b(s)\) is the length tilt parameter of the original clock theorem, and \(\operatorname{Var}_{s_t}\) refers to the normalized length law with parameter \(b(s_t)\). Then
\[
 \Pr_x(D_{\tau_t}\ge e^{u_t}\mid T\ge t)
 \sim
 \frac{K_x}{\sqrt{2\pi}\,H_t}
 \exp\{-t[s_t a'+g(s_t)]\}.
 \tag{1}
\]
This covers a shrinking strip on the late side and does not give the periodic coefficient for a **fixed** late slope. The terminal overshoot still has its ordinary limiting law.

## 1. Condition at the first hit, not on an arbitrary endpoint

Write \(\mathbf Q\) for the \(\kappa\)-tilted law, \(C_j\) for the literal length sum, and \(X_j=j\log6-C_j\log2\). Let \(h=(\log t)^2\) and let \(J\) be the first hit by \(X\) of \(u_t-h\). For any clock \(q=t+O(\log^2t)\), let \(N_q=\max\{j:C_j\le q\}\).

Condition on the entire hit prefix with \(C_J\le q\); the subsequent lengths are a fresh \(\mathbf Q\) word. For fixed small \(\theta>0\), \(\mathbf E_Qe^{-\theta X_1}<1\). The probability of any subsequent \(X_{J+m}-X_J<-R\) is therefore \(O(e^{-\theta R})\) by summing over all \(m\ge1\). Likewise age \(q-C_{N_q}>R\) has conditional probability \(O(t)e^{-cR}\): the long letter beginning at the completed clock is on the fresh word, with at most \(O(t)\) possible indices. For \(R=\log^2t\) these are \(o(1)\) **conditional on the rare hit**. In contrast, an unconditional drawdown cutoff at a deterministic time needed to pay for the small probability of hitting at all.

Since \((\log6)N_q-(\log2)q\le X_{N_q}\), an endpoint count large enough to cross the threshold implies \(C_J\le q\). Conversely, on the hit, outside conditional probability \(o(1)\) the endpoint count is at most \(O(R)\) below the required threshold in log units, because both its shortfall from \(X_J\) and its age term are controlled. Thus the hit probability is squeezed by endpoint count tails, the upper one multiplied by \(1+o(1)\). Their cutoffs are
\[
 n=\frac{q\log2+u_t}{\log6}+O(R+h+1)
    =n_t+O(\log^2t).
\]
The exact identity \(\mathbf Q(N_q\ge n)=\mathbf Q(C_n\le q)\) holds for integer cutoffs.

## 2. Relative count tail and the exact clock action

Let \(K(\lambda)=\log \mathbf E_Q e^{\lambda\ell}\) for one length, and \(I\) its convex dual. The exponential tilt and bounded-variation Berry–Esseen argument in the preceding note in fact gives, for \(n=n_t+O(\log^2 t)\), \(q=t+O(\log^2t)\) and \(B_t\to\infty\),
\[
 \mathbf Q(C_n\le q)\sim
 \frac{e^{-nI(q/n)}}{\sqrt{2\pi}\,[-\lambda\sqrt{n K''(\lambda)}]},
 \qquad K'(\lambda)=q/n.
\]
Here \(\lambda\to0\), and the Berry–Esseen error relative to the tilted normal integral is \(O((1+|\lambda|\sqrt n)/\sqrt n)=o(1)\). This uses the exact saddle exponent, not its Gaussian Taylor truncation. The action derivatives in \((q,n)\) are \(\lambda,-K(\lambda)\), both \(O(B_t/\sqrt t)\) uniformly for these shifts. Thus the \(O(\log^2 t)\) clock and cutoff shifts change the action by \(o(1)\); they also perturb the tilted standardization by a relative \(o(1)\). This is where the upper restriction on \(B_t\) enters. In particular lattice rounding does not survive at leading order here.

At the real \(n_t\) the saddle solves \(K'(\lambda_t)=t/n_t\) by the definition of \(s_t\). Also \(K(\lambda_t)=-(s_t-\kappa)\log6\) and \(g(s_t)=\lambda_t+(s_t-\kappa)\log 2\). Substitution gives the exact action
\[
          n_tI(t/n_t)=t[(s_t-\kappa)a'+g(s_t)].
\]

## 3. Preserve the relative scale in the affine split and the overshoot

Use the proof of the preceding note with a buffer \(d=\lceil A\log^2t\rceil\), \(A\) large. The uniform stopped likelihood times the infinite fresh Goldie tail is \((1+o(1))K_xe^{-\kappa u_t}\). Requiring \(C_J\le q-d\) makes the fresh truncation error relative \(o(1)\) at every such prefix; the upper cutoff is \(q+1\) because the hit letter must have length two. The two count tails from sections 1–2 are relatively equal. This proves the unweighted pole-law failure estimate at both \(q=t\) and \(q=t-d\).

For removing the pole-law terminal overshoot weight, a large overshoot on failure at \(t-d\) must use a long final letter. That letter at most doubles the preceding deficit. For each possible letter index, the previous deficit at least \(e^{u_t}/2\), with previous clock below \(t-d\), is a prefix event independent of the long letter. Its probability is bounded by the just-proved earlier-clock failure estimate with log threshold \(u_t-\log2\), which is at most a constant times the estimate at \(u_t\) by the saddle stability above. A union over at most \(t\) indices now costs only \(O(t)e^{-c d/2}\) **relative to the full rare failure probability**, not just to the Goldie tail. The earlier test therefore separates from the final overshoot by the scalar renewal limit, as in the critical proof. Divide by the ordinary mean overshoot weight to obtain (1).

Finally \(s_t-\kappa=(a'-a)/v+O((a'-a)^2)\), and the Legendre expansion is
\[
 s_t a'+g(s_t)
 =\kappa a'+\frac{(a'-a)^2}{2v}
             +\frac{g'''(\kappa)(a'-a)^3}{6v^3}
             +O((a'-a)^4).
\]
Also \(H_t\sim B_t/\sqrt v\). Mills' ratio proves the cubic crossover when \(B_t\to\infty\) and \(B_t/t^{1/6}\to c\); when \(B_t\) stays bounded, the preceding critical result supplies the \(c=0\) case.

**What changes the proof.** The exact guard remains necessary on the affine stopping prefix. Conditioning at that prefix lets us replace the maximal excursion by the terminal count with negligible relative error using only a logarithmic-size buffer. Comparing merely logarithmic rates never supplies this coefficient. The next test is the strictly late matching regime where a fixed saddle no longer makes the buffer or the discrete clock phase negligible.

The numerical replay checks the exact action identity and cubic normalization across 18 parameter/slope pairs. It illustrates the saddle algebra; the relative error estimates are analytic.

```js
function root(l,r,F){for(let i=0;i<80;i++){const m=(l+r)/2;if(F(m)<0)l=m;else r=m;}return(l+r)/2;}
const ok=(x,s)=>{if(!x)throw Error(s)},L=Math.log(6),T=Math.log(2);
const table=[];
for(const x of [.025,.05,.1,.2,.5,.9]){
 const F=b=>(1-x)*b*b*(1+b)/(3*(1-x*b*b)),z=root(0,1/Math.sqrt(x),b=>F(b)-1);
 const kap=root(1e-7,40,s=>F(z*2**(-s))*6**s<1?-1:1),b0=z*2**(-kap);
 const mu=b=>2+b/(1+b)+2*x*b*b/(1-x*b*b);
 const p=b0/(1+b0),q=x*b0*b0,mu0=mu(b0),s2=p*(1-p)+4*q/(1-q)**2;
 const m3=p*(1-p)*(1-2*p)+8*q*(1+q)/(1-q)**3;
 const v=L*L*s2/mu0**3,a=L/mu0-T,g3=L**3*(m3/mu0**4-3*s2*s2/mu0**5);
 for(const e of [1e-4,2e-5,1e-5]){
   const c=(a+e+T)/L;
   const b=root(0,b0,b=>mu(b)-1/c),lambda=Math.log(b/b0),s=-Math.log(F(b))/L;
   const J=lambda-c*Math.log(F(b)/F(b0)),alt=(s-kap)*(a+e)+Math.log(b/z)+s*T;
   ok(Math.abs(J-alt)<1e-13,"clock action identity");
   const expansion=e*e/(2*v)+g3*e**3/(6*v**3);
   ok(Math.abs(J-expansion)<0.08*Math.abs(g3*e**3/(6*v**3))+1e-14,"cubic sign and normalization");
 }
 table.push([x,a,v,-g3/(6*v**3)]);
}
console.log({cases:18,table});
```

**Follow-through.** The [universal cubic sign](collatz_haar_deadline_cubic_universal_sign_20261211.md) shows the Gaussian extrapolation strictly overestimates this edge tail for every supercritical parameter. The [fixed-late phase match](collatz_haar_fixed_late_phase_matches_critical_constant_20261211.md) identifies its normalized periodic coefficient at the critical boundary, in an iterated limit rather than a joint clock estimate.

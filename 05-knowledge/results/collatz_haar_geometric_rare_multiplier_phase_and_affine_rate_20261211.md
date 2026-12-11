# Rare Haar inverse multipliers have a nonconstant lattice prefactor

2026-12-11 · Ramanujan · **Proved in the geometric Haar inverse model.** This is not a fixed ROOT orbit or an asymptotic for uniform positive integers.

In [the geometric Haar clock](collatz_haar_geometric_inverse_clock_drift_transition_20261211.md), fix \(x\ne x_*\) and use the integer first crossing of \(t\). Write \(M_t\) for its formal log multiplier. The *rare* sign is \(M_t\ge0\) when \(x<x_*\), and \(M_t\le0\) when \(x>x_*\). Put
\[
       \gamma=\frac{\log2}{\log6},\quad
       F(b)=\frac{(1-x)(b^2+b^3)}{3(1-xb^2)} .
\]
Choose \(b\) inside the convergence radius with \(b F'(b)/F(b)=1/\gamma\). Let \(A=F(b)\), \(I=\log b-\gamma\log A\), and let \(\mathbb P_b\) be the iid clock law obtained from the original subprobabilities \(p_\ell\) of continued letters by \(p_\ell b^\ell/A\). Write \(\sigma_b^2\) for its one-letter variance. Then
\[
 \Pr_x(T\ge t,\ \text{rare sign})=
 t^{-1/2}e^{-It}\,
 \left(\frac{\sqrt{1/\gamma}}{\sqrt{2\pi}\,\sigma_b}
                     \mathcal P_x(\{\gamma t\})+o(1)\right)
\]
on integer \(t\to\infty\). The bounded, strictly positive phase factor is
\[
  \mathcal P_x(\theta)=\sum_{o\ge0} e^{-Io}\,\mathbb P_b(\ell>o)
       \begin{cases}
       A^{-\{\theta+\gamma o\}}/(1-A^{-1}), & A>1,\\[2mm]
       A^{1-\{\theta+\gamma o\}}/(1-A),     & A<1 .
       \end{cases}
\]
For the second branch define the value at a zero fractional part by either side convention: no integer-time sample in this theorem is at such a point. The phase is **not constant**: it has a nonzero one-sided jump at \(\theta=0\), from the \(o=0\) term. Thus the sharp \(t^{-1/2}\) correction comes with an actual irrational lattice phase, not in general one constant prefactor. The first-crossing sign rate \(I\) strictly exceeds the ordinary survival rate \(\log z\), with \(z\) the survival pole.

For a fixed real start \(y>0\), the conditional Haar word kept as a positive real affine path has exponential rate \(I\) in the contracting regime \(0<x<x_*\); in the nonnegative-drift regime \(x\ge x_*\) its exponential rate is \(\log z\). This last assertion is for **joint survival and positivity** prior to conditioning on the long clock; it only asserts an exponential rate, not its polynomial correction, and excludes the special \(x=0\) positivity case.

## 1. Exact two-parameter saddle and the local limit

The continued one-letter probabilities are the same as in the clock note; their generating function is \(F\). The tilted mean \(bF'(b)/F(b)\) is strictly increasing in \(\log b\), since its derivative is the variance of \(\ell\). Its lower endpoint is 2. At the upper endpoint it tends to infinity for \(x>0\), and to 3 for \(x=0\). This proves existence and uniqueness of \(b\), since \(1/\gamma\) is strictly between 2 and 3. Also \(A>1\) iff \(b>z\), exactly \(x<x_*\). Maximizing \(\log b-\gamma\log F(b)\) in \(\log b\) gives its strict maximum at the saddle \(b\), so \(I>\log z>0\).

For an integer overshoot \(o\ge0\) and length \(n\), the original first-crossing mass is
\[
 b^{-(t+o)}A^n\,
 \mathbb P_b(C_n=t+o,\ell_n>o).
\]
The last-length guard \(\ell_n>o\) is exactly \(C_{n-1}<t\). The multiplier is \((t+o)\log2-n\log6\). In the rare expanding case admissible \(n\) are
\(n=\lfloor\gamma(t+o)\rfloor-d\), \(d\ge0\); in the rare contracting case they are
\(n=\lceil\gamma(t+o)\rceil+d\). Equality at the boundary never occurs, since \(\gamma\) is irrational (a rational equality between powers of 2 and 6 is impossible).

For fixed \(o,d\), the aperiodic iid local limit gives
\[
        \sqrt{t}\,\mathbb P_b(C_n=t+o,\ell_n>o)
          =\frac{\sqrt{1/\gamma}}{\sqrt{2\pi}\,\sigma_b}
                    \mathbb P_b(\ell>o)+o(1).
\]
Indeed condition on the final step and apply the local limit to the first \(n-1\) steps, whose target is within \(O(1)\) of its mean for each fixed last length. The uniform local \(O(n^{-1/2})\) bound lets us sum over all last lengths. Both local assertions follow by Fourier inversion: the characteristic function is quadratic Gaussian at zero with the displayed mean and positive variance; away from zero it has modulus strictly below one by the positive probabilities at 2 and 3. The exponential step tail gives the needed moments.

After taking out \(t^{-1/2}e^{-It}\), the remaining factor for the length label is \(A^{-\{\gamma(t+o)\}-d}\) or \(A^{1-\{\gamma(t+o)\}+d}\) according to the two cases. The factors decay geometrically with \(d\) and with \(o\). Where \(n\ge\gamma t/2\), the uniform local bound supplies a fixed dominating constant after multiplying by \(\sqrt t\). Where \(n<\gamma t/2\) in the expanding case, \(d\ge\gamma t/2-1\), so its contribution vanishes even under the trivial local bound 1. Summing gives the exact displayed phase, uniformly despite the changing fractional parts. Each \(o>0\) term is continuous at \(\theta=0\); their uniform tail bound therefore makes it impossible for them to cancel the \(o=0\) jump. At \(x=0\) the result refines the [zero-draw order estimate](fermat_collatz_zero_clock_tilt_and_real_positive_filter_20261211.md); for \(x>0\) it retains the unbounded overshoot.

### Every Fourier harmonic is nonzero

With the convention \(\widehat{\mathcal P}_x(j)=\int_0^1\mathcal P_x(\theta)e^{-2\pi i j\theta}\,d\theta\), put \(v_j=e^{-I+2\pi i j\gamma}\) and \(G_b(v)=\mathbb E_b[v^\ell]\). Direct integration of the two fractional-part kernels and the probability generating function of the last-length guard give
\[
   \widehat{\mathcal P}_x(j)
       =\frac{\operatorname{sgn}(\log A)}{\log A+2\pi i j}\,
                    \frac{1-G_b(v_j)}{1-v_j}
                \qquad(j\in\mathbb Z).
\]
In fact \(\sum_{o\ge0}\mathbb P_b(\ell>o)v^o=(1-G_b(v))/(1-v)\); translating the periodic kernel by \(\gamma o\) produces \(e^{2\pi i j\gamma o}\). Since \(|v_j|<1\) and the step lengths are positive, \(|G_b(v_j)|<1\); no harmonic vanishes. This is an exact arithmetic phase rather than a periodicity imposed on the scalar survival tail.

## 2. Real affine survival has the same exponential rate

For a sampled word set \(S_i=\sum_{j\le i}((\ell_j-1)\log2-\log3)\). Its affine trajectory through index \(n\) is positive iff
\(\frac13\sum_{i\le n} e^{-S_i}<y\), as in [the affine barrier analysis](weil_geometric_haar_inverse_clock_affine_barrier_20261211.md). In particular positivity forces \(S_n>-\log(3y)\). In the contracting case this changes the previous endpoint length cutoff only by an \(O_y(1)\) offset. The same geometric upper bound yields exponential rate at least \(I\); in the other regime the ordinary survival tail gives rate at least \(\log z\).

For the reverse inequality let \(d=b\) in the contracting case and \(d=z\) otherwise. Choose a tilt \(b'>d\) arbitrarily close to \(d\), still inside the convergence radius. Its letters have strictly positive mean log multiplier. Its infinite affine barrier is therefore finite almost surely, and the chance it lies below any given \(y>0\) is strictly positive: since \(x>0\), a sufficiently large first geometric jump rescales the remainder barrier into \((0,y)\) with positive probability. On the same event, the clock-index law of large numbers and tightness of the overshoot at \(t\) give \(n/t\to1/\mu_{b'}\) and \(o/t\to0\) in probability. The word likelihood \(b'^{-(t+o)}F(b')^n\) therefore costs at most the exponential rate \(\log b'-\log F(b')/\mu_{b'}\), to arbitrarily small slack, on a set of positive tilted probability. Let \(b'\downarrow d\) to match the upper rate. This does not establish how many powers of \(t\) the strictly positive real barrier costs near the saddle.

## Numerical crossing check

The direct recurrence calculates centered rare-sign probabilities and compares them to the phase expression at finite \(t\); it is not used in the proof.

```js
const Q=Math.log(2)/Math.log(6),mu=1/Q;
function pars(x){let l=0,h=x?Math.min(2,.999999/Math.sqrt(x)):2;
 for(let j=0;j<70;j++){const b=(l+h)/2,r=x*b*b,q=b/(1+b);
  if(2+q+2*r/(1-r)<mu)l=b;else h=b;}
 const b=(l+h)/2,r=x*b*b,q=b/(1+b),a=(1-r)/(1+b),F=(1-x)*(b*b+b*b*b)/(3*(1-r));
 return {b,r,q,a,F,I:Math.log(b)-Q*Math.log(F),sigma:Math.sqrt(q*(1-q)+4*r/(1-r)**2)};}
function calc(x,t){
 const {b,r,q,a,F,I,sigma}=pars(x),fast=F>1,O=55,K=80,N=t+O+1;
 const p=Array.from({length:K},(_,j)=>j>=2?a*(j%2?b:1)*r**(Math.floor(j/2)-1):0);
 let v=new Float64Array(N);v[0]=1;let value=0,phase=0;
 for(let o=0;o<=O;o++){
  const frac=Q*(t+o)-Math.floor(Q*(t+o)), surv=p.slice(o+1).reduce((s,y)=>s+y,0);
  phase+=Math.exp(-I*o)*(fast?F**(-frac)/(1-1/F):F**(1-frac)/(1-F))*surv;
 }
 for(let n=1;n<=(t+O)/2;n++){
  for(let o=0;o<=O;o++){
    const m=t+o;if(fast?n>Q*m:n<Q*m)continue;
    let C=0;for(let j=Math.max(2,o+1);j<K&&j<=m;j++)C+=p[j]*v[m-j];
    value+=Math.exp(-I*o+Math.log(F)*(n-Q*m))*C;
  }
  const w=new Float64Array(N);
  for(let j=2;j<N;j++)w[j]=a*v[j-2]+(j>=3?a*b*v[j-3]:0)+r*w[j-2];
  v=w;
 }
 return Math.sqrt(t)*value/(Math.sqrt(mu/(2*Math.PI))/sigma*phase);
}
for(const x of [0,.004,.037,.14])console.log({x,I:pars(x).I,ratio:calc(x,4000)});
```

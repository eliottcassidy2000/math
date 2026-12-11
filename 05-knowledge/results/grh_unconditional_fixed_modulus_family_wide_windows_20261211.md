# A wide absolute Dirichlet zero-window law by fixed-modulus character averaging

2026-12-11 · Ramanujan · **Unconditional for the uniform family average**, not for each character, and not a proof of GRH.

Let \(q\to\infty\) range over moduli that admit primitive characters, \(Q=\log q\), and average uniformly over all primitive characters of conductor \(q\), or over either fixed parity subfamily. All windows have the **same** real ordinate center \(\tau\). In the width range
\[
 Q^{-1/2}\le L\to0,\qquad
 \log(2+|\tau|)=o\!\left(Q^{1/4}L^{-3/2}\right),
\]
put \(s=L\tau\), \(B=\log(q/(2\pi L))+\log(1+|s|)\), and use the normalization and optimizer of [the moving-window law](grh_unbounded_ordinate_centers_20261211.md). Then
\[
 \inf_g \frac{\pi L^2}{W} E_{L,\tau}(g)
   = B J_*+H_s(F_*)-J_*\log(1+|s|)+o(1).
\]
Here the single \(g\) is used on the **whole average**, \(W\) is the family size for unit weights, and the infimum is taken after averaging. The error is uniform along the stated parameter range, with no exceptional set of centers. The formula includes the full bounded Mellin-unweighting supremum for safe algebraic windows when \(e^L\) is algebraic. If \(L|\tau|\to\infty\), the residual tends to zero. For example, at \(\tau=0\) or bounded height this allows arbitrarily slowly shrinking \(L\), even when \(L^2\log q\) diverges arbitrarily far beyond the previous prime-free bound. At bounded \(\tau\) one can in fact allow every shrinking \(L\): the proof below works with \(L\sqrt Q\) bounded below by any positive constant (then \(K\delta=O(1)\)); subsequences with \(L\sqrt Q\to0\) are covered by the earlier unconditional prime-free theorem.

## 1. Cancel the common translated prime sum in the character coordinate

For the primitive family, ordinary character orthogonality followed by conductor Möbius inversion gives the exact trace
\[
 C_q(n)=\sum_{\chi\bmod q}^{*}\chi(n)
       =\sum_{\substack{d\mid q\\d\mid n-1}}\phi(d)\mu(q/d)
       \qquad ((n,q)=1).
\]
The trace is zero when \((n,q)>1\). In parity \(\varepsilon\in\{+1,-1\}\) take \([C_q(n)+\varepsilon C_q(-n)]/2\). For \(n\ge2\), both terms have absolute value \(O(n^2)\), by bounding the divisor sum of \(n\pm1\). The family size is \(\phi^*(q)\gg q/Q^{C}\) for some absolute \(C\): the local factors are \(p-2\) at \(p\Vert q\), and \(p^k(1-1/p)^2\) at \(p^k\Vert q\), \(k\ge2\). The only vanishing obstruction is \(2\Vert q\), excluded by hypothesis; the other factors lose at most \(\exp(O(\sum_{p\mid q}1/p))\) up to an absolute constant. Splitting at \(Q\), even the integer harmonic bound gives \(\sum_{p\mid q}1/p=O(\log(2+Q))\). Also \(|C_q(-1)|=O(1)\), so either parity has the same lower size bound.

For a profile with absolute weight \(w(y)=|yF(y)|\), write \(J=\int w/2\). Use the real bandlimited sandwich of [the wide critical-line argument](grh_critical_line_larger_bandwidth_and_box_alias_budget_20261211.md), in its [subexponential-kernel version](zeta_absolute_windows_arbitrary_shrinking_width_20261211.md); its angular cutoff is \(H\) and the Fourier bound is \(O(J\min(1,|\xi|^{-2}))\). The arithmetic cutoff in the explicit formula is \(e^{K}\), \(K=LH\). The prime phase at \(n\) includes \(n^{\pm i\tau}\), independent of the character. Thus the averaged prime error is
\[
 \ll J L^2\frac{Q^{C}}q\sum_{2\le n\le e^K}
             \frac{n^2\Lambda(n)}{\sqrt n(\log n)^2}
 \ll J e^{-Q+O(K+\log Q)}.
\]
There is no principal-character pole because the family is primitive with conductor \(q>1\). The decoupling fails for arbitrary character-dependent translated centers or a sparse unstructured choice of characters.

## 2. Wide tests need a *weighted* zero-density estimate

Put \({\cal Y}=Q^{1/4}L^{-3/2}\), \(Z=\log(2+|\tau|)+\log Q=o({\cal Y})\). Choose a sufficiently slowly growing \(h=Q^{o(1)}\to\infty\) with \(h^2 Z=o({\cal Y})\), and take
\[
 H=\sqrt Q\,h,\qquad K=LH,\qquad \delta={\cal Y}/(hQ).
\]
Then \(B\asymp Q\), \(K\ge h\), \(K\delta=1/\sqrt{L\sqrt Q}\le1\), and
\[
 Q/H^2=h^{-2},\qquad L^2\delta^2(1+K)Q=O(1/h),\qquad \delta Q\gg Z.
\]
The real spectral density of \(w\) has the moving logarithm \(\log|y+s|\). Retain it rather than approximating by a constant when the scaled center remains bounded.

As in the [almost-all-height proof for zeta](zeta_absolute_windows_arbitrary_shrinking_width_20261211.md), first filter the real spectral variable by \(f(y/Q^5)\), where \(f\) is a nonnegative fixed physical band function, \(f(0)=1\), at most one on the real axis, and decays like \(e^{-c\sqrt{|y|}}\). Multiplication enlarges the physical support by \(O(Q^{-5})\) and can only reduce the real ordinate samples. For a competitor of cost \(O(Q)\), the unconditional coarse bound gives prefilter mass \(O(Q/\log(1/L))\); for trials the mass is bounded. The weighted absolute mass and curvature tails of the filtered weight beyond \(Y/2\), \(Y=Q^{10}\), beat \(Q^{-C}e^{-C K}\) for every fixed \(C>0\). Indeed the prefilter transform and its first two derivatives are uniformly \(O(Q/\log(1/L))\) by reproduction; the filter's real derivatives have comparable decay by Cauchy bounds, and the local absolute-curvature bound charges intervals to these three derivatives in fixed enlargements. The tails of the complex sandwich on far zeros are controlled by the same two-piece convolution (near input, far kernel, or far input, full-strip kernel), which has subexponential real decay and full-strip cost \(e^{O(K)}\). Thus far-zero errors are \(O(Q^{-2})\) after the ordinary weighted unit-bin zero bound, with no density substitution on an unbounded height interval.

Set \(T_0=2+|\tau|+2Y/L\), with \(\log T_0=O(Z)\). Use the classical single-modulus [Montgomery density theorem, Theorem 12.1](https://link.springer.com/chapter/10.1007/BFb0060863), in the power-of-log form
\[
 \sum_\chi^* N(\sigma,T_0,\chi)
 \ll (qT_0)^{3(1-\sigma)/(2-\sigma)}(\log(qT_0))^C
 \quad (1/2\le\sigma\le4/5).
\]
Only \(1/2\le\sigma\le3/4\) is needed; see also the classical estimate as recorded in [Zeros of Dirichlet L-functions near the critical line](https://doi.org/10.1112/mtk.12239). The logarithmic loss, not a fixed \(q^\epsilon\) loss, is essential here. For displacements \(v=|\beta-1/2|\) in \([\delta,3/10]\), the averaged counting tail is at most \(Q^{C'}e^{O(Z)-cQv}\), including left-hand zeros by reflection. The sandwich evaluation at such a zero is at most a polynomial in \(Q,H\) times \(J e^{C K v}\), by Fourier inversion (the same bound holds at the real projection). Integrate the **displacement-weighted** tail; since \(K=o(Q)\), the exponential factor is absorbed before integration. The resulting near bad-zero cost is \(O(Q^{-2}J)\), using \(\delta Q\gg Z\) with the ratio tending to infinity. For \(v>1/4\) use the count at \(3/4\) and the full-strip cost \(e^{O(K)}\). Bounding all bad zeros by \(e^{O(K)}\) before integrating would in general fail.

For \(v<\delta\), pair the zeros at a common ordinate with reflected displacements, within the same primitive character by the functional equation and conjugation. The paired Taylor error normalized by \(L\) is \(O(L^2\delta^2(1+K)QJ)+O(Q^{-2})\): use the narrow complex second-derivative kernel and its normalized sample bound \(O((1+LH)D)\), where
\[
 D(y)=\log(q/(2\pi L))+\log(2+|y+s|).
\]
This is the same unit-bin loss as in [the earlier zeta proof](zeta_wide_absolute_windows_almost_all_heights_20261211.md); \(K\delta\le1\) keeps its shifted kernel in the bounded local strip. The real sandwich mass error is \(O(QH^{-2}J+J/H)+O(Q^{-2})\), including \(J/H\) for the bare log well from its integrable unit neighborhood. The true real gamma density differs from its bare logarithm by an integrable translated error, costing \(O(LJ)\) by the supremum bound on the test. This transfers the explicit formula to the actual **absolute ordinate** budget, with no assumptions on the real parts of the zeros.

## 3. Optimize the same moving two terms

Writing \(w\) for the filtered weight, the comparison just proved is
\[
 C_L(w)=BJ+\tfrac12\int w(y)
      \{\log|y+s|-\log(1+|s|)\}\,dy
       + o(1)J+O(Q^{-2}).
\]
The real log well is uniformly controlled by the local supremum at its pole and the \(\log(2+|y|)\) moment away from the pole. The two-filter argument in [the unbounded-center law](grh_unbounded_ordinate_centers_20261211.md) now applies unchanged: signed competitors of cost no more than \(BJ_*+O(1)\) have filtered \(J=O(1)\), excess \(J-J_*=O(\log Q/Q)\), and a second filter at radius \(R\) bounds their tails by \(O(1/R+\log Q/Q)\) up to the first cutoff. This gives log-weighted tightness and local uniform convergence to \(F_*\) by the same centered uniqueness. Dilation costs \(O(Q^{-5})\) in leading mass. The two-term value follows uniformly in the translated pole location.

For precision about the algebraic and shifted claim, choose the ordinary symmetric four-box preprofile at grid size \(P=\lceil B\log(2+B)\rceil\). Its complex lines have uniformly bounded weighted mass and logarithmic tails by the [exact alias estimate](grh_critical_line_larger_bandwidth_and_box_alias_budget_20261211.md). Apply the comparison separately to each such line. Removing the auxiliary filter changes the raw trial cost by \(o(1)\): on \(|y|\le B^3\) the filter loss is \(O(B^{-4})\) multiplicative, and beyond that the raw four-box bin envelope has integral \(O(P^4(B+\log B)/B^6)=o(1)\). For shift \(\epsilon\in[0,L]\), the physical factor \(e^{-\epsilon/2}\) beats the centered \(O(\epsilon^2\log(2/\epsilon))\) mass cusp, while the translated residual changes by \(O(\epsilon)\), as in [the full-shift note](grh_full_shifted_budget_no_log_loss_20261211.md). Inward reflection and the tilted short boxes cost only \(O(L^2(B+\log(2P))/P)\) in the normalized budget. The unshifted member supplies the required lower bound for the supremum. No finite-\(L\) statement that the maximum occurs exactly at zero shift is needed.

**Dictionary limits.** The same physical window is tested after taking a trace over a whole conductor family; it is not average-then-recover for individual characters. [S72's cyclic trace carrier](session72_even_graph_unifying_carriers_20261026/session72-even/EVEN_GRAPH_OPERATION_ENVELOPE.md) separates pair marks from an exact harmonic quotient, [S144](session144_jacobian_eth_mrb_20261103/SYNTHESIS.md) keeps hidden sheets separate from observed fibers, and [S239's precision engine](session239_sequence_engines_20261110/README.md) retains the operation-specific cutoff. Here the common translated phase and the displacement-weighted tail are the needed sidecars. This does not transfer to a signed pole discriminator, thin character selections, or arbitrary large unrelated centers.

## Finite check of the character trace

Enumerate the primitive characters on the local prime powers for \(q\le85\), then compare their CRT-products against the conductor-inverted trace for every tested unit. The analytic proof does not depend on these numeric root-of-unity checks.

```js

const assert=(b,s)=>{if(!b)throw Error(s)};
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const pow=(a,k,m)=>{let r=1;while(k--){r=r*a%m;}return r;};
function factors(q){const f=[];for(let p=2;p<=q;p++)if(q%p===0){let k=0,m=1;while(q%p===0){q/=p;k++;m*=p;}f.push({p,k,m});}return f;}
const phi=d=>factors(d).reduce((r,{p})=>r/p*(p-1),d);
function mu(d){const f=factors(d);return f.some(z=>z.k>1)?0:(f.length%2?-1:1);}
function mob(q,n){
 let s=0;for(let d=1;d<=q;d++)if(q%d===0&&(n-1)%d===0)s+=phi(d)*mu(q/d);
 return s;
}
function local({p,k,m},n){
 if(p===2&&k===1)return [0,0,0];
 let terms=[];
 if(p===2&&k===2){terms=[n%4===1?0:.5];}
 else if(p===2){
  const order=2**(k-2),sg=n%4===1?0:1;
  const target=sg?m-n:n;let j=0;while(pow(5,j,m)!==target)j++;
  for(let v=1;v<order;v+=2)for(let e=0;e<2;e++)terms.push(v*j/order+e*sg/2);
 }else{
  const order=phi(m);let g=2;
  while(factors(order).some(({p})=>pow(g,order/p,m)===1)||gcd(g,m)>1)g++;
  let j=0;while(pow(g,j,m)!==n)j++;
  for(let h=0;h<order;h++)if(k===1?h!==0:h%p!==0)terms.push(h*j/order);
 }
 return [terms.reduce((r,t)=>r+Math.cos(2*Math.PI*t),0),terms.reduce((r,t)=>r+Math.sin(2*Math.PI*t),0),terms.length];
}
let checks=0;
for(let q=3;q<=85;q++)for(let n=-q;n<=q;n++)if(gcd(n,q)===1){
 let re=1,im=0,w=1;for(const z of factors(q)){const m=z.m;const [a,b,k]=local(z,((n%m)+m)%m);[re,im]=[re*a-im*b,re*b+im*a];w*=k;}
 assert(Math.abs(re-mob(q,n))<1e-8&&Math.abs(im)<1e-8,"primitive character trace");
 assert(w===mob(q,1),"primitive count");checks++;
}
console.log({checks});
```

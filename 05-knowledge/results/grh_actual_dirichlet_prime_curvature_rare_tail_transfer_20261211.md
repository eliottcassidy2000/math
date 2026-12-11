# The prime-phase tail exponent transfers to actual Dirichlet characters

2026-12-11 · Ramanujan · **Unconditional for a specified prime polynomial.** Let \(q\) tend to infinity through odd primes, and sample a primitive character modulo \(q\), in either fixed parity family or their full union. For real \(t\), define
\[
      P_{\chi,X}(t)=\sum_{p\le X}
        \frac{\chi(p)p^{it}}{\sqrt p\,\log p},\qquad K=\log X .
\]
The following rates hold **uniformly at each deterministic center** \(t\in\mathbb R\) (not a simultaneous supremum over centers).

1. If \(u\to\infty\), \(K/\log u\to C>2\) allowing \(C=\infty\), put \(v=u^2(\log u)^2\) and \(J=8/(1-4/C^2)\). If
\[
                         \liminf\frac{\log q}{vK}>J,
\]
then \(-\log\Pr_\chi(|P_{\chi,X}(t)|\ge u)\sim Jv\).
2. If \(X\sim A u^2(\log u)^4\) for \(A>4\), put \(v=u^2(\log u)^3\), and use the [Bessel rate \(I_A\)](grh_prime_phase_exact_tail_and_critical_cutoff_20261211.md). Let \(\theta_A=I_A'(1)\), the unique positive saddle. If
\[
                       \liminf\frac{\log q}{vK}>\theta_A/2,
\]
then \(-\log\Pr_\chi(|P_{\chi,X}(t)|\ge u)\sim I_A(1)v\).

This goes beyond the upper estimate on diagonal moments, but concerns the displayed first-prime-power envelope polynomial. It is not a claim about the full optimized zero window, arbitrary sandwich multipliers, or GRH.

## 1. Matching high moments at a deterministic center

Expand \(P_{\chi,X}(t)^s\). Its product labels are positive integers at most \(X^s\); conjugate the other \(s\) factors for the \(2s\)-th absolute moment. When \(2X^s<q\), distinct labels can be neither equal nor negatives modulo \(q\). The complete all-character trace sees equality of labels only; a parity trace has the additional sign at *negative* congruence, which is absent. Hence over the full odd family the moment matches the independent Steinhaus model **exactly**, for every \(t\). For the even primitive family the only discrepancy is removal of the principal character: the exact normalized moment is \((q-1)/2\) times the model diagonal minus \(|P_{\chi_0,X}(t)|^{2s}\), divided by the family size \((q-3)/2\). Averaging unrestricted primitive characters similarly just removes the principal character from the full trace.

Use the upper bound \(|P_{\chi_0,X}(t)|^{2s}\le\exp(sK+O(s))\), uniformly in center, by summing the coefficient envelope. When \(s/v\) is in a fixed neighborhood of the target positive moment order and \(sK\le(1-\eta)\log q\) for fixed \(\eta>0\), the error after normalization by \(u^{2s}\) is superexponentially small on the speed \(v\), since \(K\to\infty\). In particular the moments retain their logarithmic asymptotics even if their normalized expectations are exponentially small.

## 2. The right transform is a moment tilt, not a value mgf

Let \(Y=|S_X|/u\) in the independent model. The earlier cutoff result gives speed \(v\) and right-tail rate \(I(r)\) at every fixed \(r>0\) in its attainable interior. In the first regime \(I(r)=Jr^2\). In the second it is the convex dual of \(\Psi_A\) evaluated at \(r\), finite for \(0<r<\sqrt A/2\) and tending to infinity at the right endpoint. For the first formula replacing \(u\) by \(ru\) does not change the logarithmic cutoff parameter. For the second use the limiting log mgf of \(S_X/u\) directly, so the cutoff parameter stays \(A\) during the threshold change.

Layer-cake integration of these probabilities gives for each \(b>0\)
\[
 \lim\frac1v\log\mathbf E Y^{bv}
      =\Lambda(b)=\sup_{r>0}\{b\log r-I(r)\}.
\]
Here and below allow exponent sequences tending to \(b\) after division by \(v\). For completeness, on any compact attainable positive range use finite multiplicative bins for \(r\) and the continuity of \(I\); for small \(r\) the moment contribution is bounded by the endpoint power. Large \(r\) in the first regime is uniformly negligible: the infinite independent prime sum's projection mgf dominates that of every truncation, giving \(\Pr(Y\ge r)\le4\exp[-c(ru)^2\log^2(ru)]\) for all \(r\ge2\) and large \(u\), by four projections and the mgf bound. In the second regime there is a deterministic bound \(\sqrt A/2+o(1)\) on \(Y\); the probability near that endpoint is bounded using a fixed nearby threshold with arbitrarily large finite rate. Lower bounds come from the contribution above a single fixed threshold \(r\).

The \(\log r\) objective is strictly concave in \(r\) on the increasing-rate domain. Its unique maximizer satisfies \(b=r I'(r)\), so the limiting moment cumulant is differentiable with \(\Lambda'(b)=\log r\). In particular take \(b_*=I'(1)\); then \(\Lambda(b_*)=-I(1)\), \(\Lambda'(b_*)=0\). The moments with \(s=\lfloor b v/2\rfloor\) transfer by section 1 for \(b\) in a neighborhood of \(b_*\) under the stated assumptions: \(b_*=2J\) in regime 1 and \(\theta_A\) in regime 2. Arbitrary real moment exponents in that neighborhood are squeezed between adjacent even ones using monotonicity of \(L^p\)-norms.

For actual characters set \(W=\log(|P_{\chi,X}(t)|/u)\), with \(-\infty\) allowed. The transferred cumulant for \(vW\) in this neighborhood gives the upper rate by Markov at \(b_*\). For the lower bound tilt the character law by the normalized weight \(\exp(bvW)\) with \(b>b_*\) just above \(b_*\). Differentiability and exponential Markov at nearby exponents make \(W\) concentrate under the tilt near \(\Lambda'(b)>0\). Undo the tilt on a small positive neighborhood and send \(b\downarrow b_*\). This proves the matching rate. The trace errors and all tilted bounds are independent of \(t\), so the stated uniformity holds. The argument avoids approximating a value-mgf by a truncated Taylor polynomial at its much larger frequency.

**Scope of the transfer.** The entropy improvement for zero windows involved coefficient upper bounds and chaining over centers; the present rare-tail lower bound uses the actual positive coefficient envelope and deterministic center, so does not say that exceptional window costs occur at this rate. A next test is to compute the analogous rate for the nonconstant sandwich multipliers at the threshold cutoff and determine whether its lower bound survives the optimization over admissible window profiles.

The replay checks the exact fixed-parity product trace in a finite field, with actual prime labels and corrected principal contribution.

```js
const M=401, q=101, ok=(x,s)=>{if(!x)throw Error(s)};
function pow(a,n,m=M){let r=1;for(;n;n=n>>1,a=a*a%m)if(n&1)r=r*a%m;return r;}
function primitive(q){
 for(let a=2;a<q;a++){let v=1,j=0;do{v=v*a%q;j++;}while(v!==1);if(j===q-1)return a;}
 throw Error("primitive");
}
const index=Array(q).fill(-1),g=primitive(q),z=pow(primitive(M),4);
for(let e=0,a=1;e<100;e++,a=a*g%q)index[a]=e;
let cases=0;
for(let count=1;count<=3;count++)for(let s=1;s<=2;s++){
 const p=[2,3,5].slice(0,count),weight=[1,3,6].slice(0,count), coeff=new Map([[1,1]]);
 for(let j=0;j<s;j++){
  const next=new Map;for(const [a,c] of coeff)for(let i=0;i<count;i++)next.set(a*p[i],((next.get(a*p[i])??0)+c*weight[i])%M);
  coeff.clear();for(const x of next)coeff.set(...x);
 }
 const diag=[...coeff.values()].reduce((a,b)=>(a+b*b)%M,0),zero=pow(weight.reduce((a,b)=>a+b,0),2*s);
 for(let parity=0;parity<2;parity++){
  let sum=0;
  for(let j=parity||2;j<100;j+=2){let U=0,V=0;for(let i=0;i<count;i++){
    const e=(j*index[p[i]])%100;U=(U+weight[i]*pow(z,e))%M;V=(V+weight[i]*pow(z,(100-e)%100))%M;
  }sum=(sum+pow(U*V%M,s))%M;}
  ok((sum-(parity?50*diag:50*diag-zero))%M===0,"primitive parity trace");cases++;
 }
}
console.log({cases});
```

**Height-bank follow-through.** The [two-height critical law](grh_two_height_critical_prime_phase_joint_tail_20261211.md) keeps the relative phase and transfers both moduli by a perturbed moment tilt. [Separated heights](grh_separated_critical_heights_strict_rare_tail_dependence_20261211.md) retain strict rare-tail dependence despite uniformly averaged relative angles. The [nonresonant bank law](grh_nonresonant_height_bank_random_flight_cutoff_20261211.md) identifies the finite-rate cutoff through a planar random flight. These still concern the same displayed first-prime-power polynomial, not the optimized zero window. The [arithmetic-progression triple](grh_arithmetic_progression_three_height_elliptic_cutoff_20261211.md) has a distinct elliptic-integral cutoff and an explicit optimal relative phase.

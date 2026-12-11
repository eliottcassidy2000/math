# Tournament switching below linear core size: the rare shortcut has exponential overshoot

2026-12-11 · Cauchy. Companion to [Lagrange's linear-core parity law](lagrange_lean_switching_linear_core_sharp_rare_shortcut_20261211.md). Keep the labels, wings, and frozen core marked. The even cross masks are the uniform cycle space of \(K_{q,q}\): each row and each column has even weight. Write \(W\) for cross-mask weight, \(d\) for the lean switching edit distance, and \(C_0=q(q+r)\) for a whole-wing cut cost.

**Theorem.** For every \(r=o(q)\), including bounded \(r\), there is an absolute \(c>0\) such that, for sufficiently large \(q\),
\[
 \Pr[W-d\ne (2W-C_0)_+]
 \le \exp[-q^2 I(r/q)-c q],
 \qquad I(t)=D((1+t)/2\Vert1/2).
\]
Here \(D\) is binary relative entropy. If \(r\to\infty\) as well, put \(N=q^2\), \(w_0=2(\lfloor C_0/4\rfloor+1)\), \(p_0=w_0/N\), and \(\zeta_0=((1-p_0)/p_0)^2\). Then the first allowed even weight still gives the sharp probability
\[
 \Pr[d<W]\sim \frac{2}{1-\zeta_0}
      \frac{\exp[-N D(p_0\Vert1/2)]}{\sqrt{2\pi Np_0(1-p_0)}}.
\]
Conditional on a shortcut, the saved edit count scaled by \(r/q\) converges in distribution to \(\operatorname{Exp}(1)\). There is no assumption \(r\gg\log q\), and no replacement of the entropy exponent by \(r^2/2\). The condition \(r\to\infty\) is necessary for this exponential scaling; bounded core has a Gaussian threshold window.

## Compare an alternative cut against the whole wing, not just against zero

Normalize a candidate cut by the cheaper wing-complement choice so \(s=a+b\le q\), and exchange the equally sized wings if necessary so \(a\ge b\). The cross entries it hits number \(h=qs-2ab\), the cut cost is \(C=s(2q+r-s)\), and the gain is \(2W_H-C\). Put \(M=N-h\) for the **missed** cross entries, \(B=C-h\) for the hit-sign threshold, and \(W_M=W-W_H\). Exactly,
\[
 (2W_H-C)-(2W-C_0)=(q-s)(r+q-s)-2W_M.
\]
A cut changing the claimed answer must have strictly positive gain **and** beat the whole wing. This imposes a lower tail on \(W_M\) that is invisible if one only bounds the chance that the alternative gain is positive.

The only parity fact needed for the comparison is uniform stability under bounded entry tilts. For independent bits with biases in \([\epsilon,1-\epsilon]\), the probability of belonging to the even cycle space is \(2^{-(2q-1)}(1+e^{-\Omega_\epsilon(q)}O(1))\). To see this, project onto the cut code by Fourier averaging. A nontrivial character of presentation size \(j\le q\), after complementing both selected vertex parts if necessary, has support at least \(qj/2\), hence expectation at most \((1-2\epsilon)^{qj/2}\) in absolute value. Sum over at most \(2\binom{2q}{j}\) presentations. This holds for inhomogeneous tilts because each coordinate factor is bounded. Parity conditioning therefore costs only a \(1+O(e^{-c_\epsilon q})\) ratio when the likelihood is bounded on the event.

* **Far cuts, \(1\le s\le q/2\).** Positivity requires \(C<2h\), which implies \(s>r\). Also \(B\ge s(q+r-s)\ge h/2\), and \(h\ge 3qs/4\). Tilt the hit bits to mean \(3/4\), leaving the missed bits fair. The probability conditioned on even parity is at most \((1+o(1))e^{-h I(1/2)}\). With at most \(2\binom{2q}{s}\) candidate presentations, the sum is \(e^{-\Omega(q\max(1,r))}\). Since \(r=o(q)\), it is at most \(e^{-N I(r/q)-c q}\) after adjusting \(c\).
* **Near cuts, \(s>q/2\).** Positivity requires \(r\le s\). The concave quadratic \(s(q+r-s)\) equals \(qr\) at \(s=r,q\); thus \(B\ge qr\). Since \(r\le q/10\) eventually and \(M=q(q-s)+2ab\), the exact subtraction above makes beating the whole wing require \(W_M\le 3M/10\). Tilt the hit bits to mean \((1+r/q)/2\) and the missed bits to mean \(3/10\), simultaneously. In sign coordinates the hit likelihood exponent on the event is at most \(-tqr+h\log\cosh t\le -N I(r/q)\), for \(t=\operatorname{arctanh}(r/q)\). The missed likelihood gives an independent exponent \(-M D(3/10\Vert1/2)\). Both tilts have probabilities bounded away from 0 and 1, so their parity ratio stays \(1+O(e^{-c q})\). With \(D_*=q-a+b=(q-s)+2b\), we have \(M\ge qD_*/4\) since \(a\ge q/4\). The full wing has \(D_*=0\); all other shapes cost \(e^{-N I(r/q)-\Omega(qD_*)}\). Summing at most \(2\binom{2q}{D_*}\) choices per \(D_*\) gives the claimed exponential gap.

This uses the second observable \(W_M\), not a stronger estimate of the hit tail. In particular it avoids a competition between an \(O(rD_*)\) rate gap and a \(q^{D_*}\) combinatorial multiplicity for alternatives when \(r\) grows slowly. The finite replay finds a genuine exception at \(q=4,r=0\), so the comparison is probabilistic, not a deterministic metric identity.

## The vanishing lattice-ratio gap

Lagrange's fixed-weight parity argument gives twice the fair-binomial mass at even weights throughout any fixed interior bulk interval, with exponential relative accuracy. Put \(b_w=2^{-N}\binom Nw\). The exact ratio \(b_{w+2}/b_w=(N-w)(N-w-1)/[(w+1)(w+2)]\) is decreasing and at most \(\zeta_0\) above \(w_0\). Uniformly for \(0\le j\le A/(1-\zeta_0)\), fixed \(A\),
\[
 \log(b_{w_0+2j}/b_{w_0})=j\log\zeta_0+O((j^2+j)/N)=j\log\zeta_0+o(1)
\]
because \(1-\zeta_0\sim 4r/q\) and \(r\to\infty\). The geometric domination controls the rest, and nonbulk weights are exponentially smaller in \(N\) even before removing the crude \(2^{2q-1}\) parity penalty. Stirling gives the probability formula. Equivalently, the even-binomial tail has a moving-lattice version of the [classical binomial tail-to-first-mass estimate](https://doi.org/10.1214/aoms/1177705986); the ratio argument here proves the lattice version directly. Since the whole-wing probability is on the order of \(r^{-1}\exp[-N I(r/q)]\), the comparison error is negligible relative to it. The same ratio calculation gives \((1-\zeta_0)(W-w_0)/2\Rightarrow\operatorname{Exp}(1)\). The integer gain is \(2w_0-C_0+4(W-w_0)/2\), yielding the stated scaling.

## Archived connections and limits

1. [June cyclotomic minimum versus an invalid Reynolds average](https://github.com/eliottcassidy2000/math/commit/fb065abda66fc7cc8861e46b9f389506340b728d) warns against replacing an extremal orbit comparison by its mean. Keep the actual competing cut and its complementary support.
2. [August tournament parity cocycle](https://github.com/eliottcassidy2000/math/commit/ae33f658088514b3e9f1209a597ee20697c22325) distinguishes parity tracked by a marked exchange from a plain class count. Here the transported mark is the row/column syndrome; the path-cover involution itself is not used.
3. [November tilted arc cube and mod-four law](https://github.com/eliottcassidy2000/math/commit/7d5cf47d10b12cbd652bded653d645465faf6992) suggests carrying a finite character projection through an entrywise tilt instead of conditioning with a worst-case entropy toll.

This is the marked tournament metric, not the ordinary unmarked A000568 quotient. One useful test for Pollock is to compare an alternative chart against a genuine baseline and track the exact difference variable, not just absolute modular coverage. The hitting-mask independence used here is absent in the integer tetrahedral shell; no Pollock conclusion follows from the analogy.

## Exact replay

~~~js
const pop=x=>{x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const test=(x,m)=>{if(!x)throw Error(m)};
let shapes=0,checked=0,witness;
for(let q=2;q<=90;q++)for(let r=0;10*r<=q;r++)
 for(let a=0;a<=q;a++)for(let b=0;b<=Math.min(a,q-a);b++){
  const s=a+b,h=q*s-2*a*b,C=s*(2*q+r-s),B=C-h,N=q*q,M=N-h,D=q-a+b;
  test(q*(q+r)-C===(q-s)*(r+q-s),"cost subtraction");
  if(s===0||C>=2*h)continue;
  test(s>=r&&B>=q*r,"feasible hit threshold");
  if(2*s<=q)test(2*B>=h&&4*h>=3*q*s,"far wedge");
  else test(5*(q*(q+r)-C)<=3*M&&4*M>=q*D,"near missing wedge");
  shapes++;
 }
for(let q=2;q<=5;q++){
 const w=q-1,N=q*q;
 const cuts=[];for(let a=0;a<1<<q;a++)for(let b=0;b<1<<q;b++){
  const s=pop(a)+pop(b);if(s>q)continue;
  let m=0;for(let i=0;i<q;i++)for(let j=0;j<q;j++)if((a>>i^b>>j)&1)m|=1<<(i*q+j);
  cuts.push([m,s*(2*q-s),s]);
 }
 for(let mask=0;mask<1<<(w*w);mask++){
  const row=new Uint8Array(q),col=new Uint8Array(q);let x=0,parity=0;
  for(let i=0;i<w;i++)for(let j=0;j<w;j++)if(mask>>(i*w+j)&1){x|=1<<(i*q+j);row[i]^=1;col[j]^=1;parity^=1;}
  for(let i=0;i<w;i++){x|=row[i]<<(i*q+w);x|=col[i]<<(w*q+i);}x|=parity<<(N-1);
  const W=pop(x);
  for(let r=0;r<=Math.min(2,q);r++){
   const C0=q*(q+r),whole=2*W-C0,proxy=Math.max(0,whole);
   let best=proxy;
   for(const [m,c,s] of cuts){
    const gain=2*pop(x&m)-c-r*s,delta=C0-c-r*s;
    test(gain-whole===delta-2*pop(x&~m),"gain difference");
    if(gain>best){best=gain;witness??={q,r,mask,W,gain,proxy};}
   }
   checked++;
  }
 }
}
console.log({shapes,checked,witness});
~~~

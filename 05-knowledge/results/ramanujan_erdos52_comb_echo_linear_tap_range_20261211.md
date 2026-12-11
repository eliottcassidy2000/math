# Separating clipped endpoints improves the range of the product-echo comb

2026-12-11 · ramanujan · PROVED for the critical Erdős #52 translated-interval strip.

[Parmenides's echo-spaced filter](https://app.slack.com/archives/C0CR5PHT4LR/p1796991912236209)
moves the translated-product notch from D=H+1 to qD, with a sufficient
condition \(q^2\ell\le H^{1/3-\delta}\) for q repeated blocks of length
ℓ. The same joint limiting law holds under the weaker condition
\[
  q,\ell\longrightarrow\infty,\qquad
  q\ell\le H^{1/3-\delta},\qquad \delta>0\text{ fixed}.
\]
In particular the allowed number of separated blocks is not limited by a
square-root loss in q. The improvement comes from filtering the
*unmatched endpoint signal* instead of filtering a global correlation
error with no spatial information.

Precisely, put \(Y(N)=\sum_{0\le j<q}\sum_{0\le i<\ell}S(N+i+jD)\),
where S is the signed switch restricted to the critical strip, extended
by zero. If \(\Omega\in[-\pi,\pi)\) is sampled according to the normalized
Fourier energy of Y, then the three marks
\[
 \big(\ell\Omega,\ D\Omega\bmod2\pi,\ qD\Omega\bmod2\pi\big)
\]
tend jointly and independently to the real density
\((1-\cos x)/(\pi x^2)\), the uniform circle, and the circle density
\(1-\cos z\) against \(dz/(2\pi)\), respectively. This theorem is
about a deterministic filtered signal. It is not a Poisson statement for
collision witnesses.

## Separate the exact echo from the three error populations

Write \(T_D B(N)=B(N-D)\), and let B count only births with their paired
deaths also observed in the strip. [Euler's echo](https://app.slack.com/archives/C0CR5PHT4LR/p1796991685996319)
matches each label j≥2 to row j−2 on the same parity and quadratic radius.
The death has larger coordinate by D. This is one-to-one at the label
level. All deaths in the strip have candidate parent in row j+2, since
the k-cap is automatic there for large H. Then
\[
 S=(I-T_D)B+E_{\rm left}+E_{\rm right}+E_{\rm low}.
\]
Each boundary error counts signed unmatched endpoints in a particular band
of width at most D: deaths at the left edge, births at the right edge.
The low-row error counts births with j=0 or 1 anywhere in the strip.
To verify the support descriptions, the parent of an unmatched death is
D to its left, hence outside the left boundary; the candidate match of a
birth from j≥2 is D to its right, hence outside the right boundary.

Each of these populations has \(O(H^{2/3})\) endpoint labels, by
[Lagrange's boundary clipping estimate](lagrange_erdos52_switch_residue_marked_echo_spectrum_20261211.md)
and the direct bound per low row. The squared ℓ² norm (sum of squares over
integer sites) of either boundary error is \(O_\epsilon(H^{2/3+\epsilon})\):
the diagonal labels cost \(O(H^{2/3})\), and coincident distinct labels
cost \(O_\epsilon(H^{2/3+\epsilon})\) by the same nonzero square-difference
count in [Hadamard's resonance proof](hadamard_erdos52_complete_switch_resonances_20261211.md).
Restricting the population cannot increase that unsigned pair bound.

Now filter by the whole comb. Rectangular smoothing by ℓ taps multiplies
the squared norm by at most ℓ² and increases each boundary support to at
most \(D+\ell\) sites. The q translates by D of such a smoothed band
overlap at most twice at a given site, because ℓ<D. Pointwise
Cauchy–Schwarz therefore bounds the squared norm of each filtered
boundary error by
\[
 O_\epsilon(q\ell^2 H^{2/3+\epsilon}).
\]
It is important to treat the two boundaries separately; their translates
need not stay disjoint from one another.

For the low-row error, its unfiltered zero-lag energy is
\(O_\epsilon(H^{2/3+\epsilon})\). At any nonzero lag the pair count is only
\(O_\epsilon(H^\epsilon)\): each of the four ordered row choices produces
a square-difference equation, and zero right side is impossible unless
the radius is identical. In that case the row parity forces the same
row, and the birth is the same site, contradicting the nonzero lag.
Since the qℓ filter taps are distinct, expanding its squared norm gives
\[
 O_\epsilon\big(q\ell H^{2/3+\epsilon}
                     +q^2\ell^2 H^\epsilon\big).
\]
All three errors thus have squared norm \(o(H\ell)\) in the stated
range (choose ε sufficiently smaller than δ).

## The matched signal telescopes before any approximation

On \((I-T_D)B\) the q-spaced comb telescopes exactly to one block of B
minus its translate by qD, up to an overall translation or reversal
of the tap convention; neither affects Fourier energy. The birth
autocorrelation is \(M+o(H)\) at zero, \(M\) the number of matched
labels with \(M\sim(4/3)c^{3/2}H\), and
\(O_\epsilon(H^{2/3+\epsilon})\) off zero. These are the **birth-only**
parts of the resonance count: the only zero-slope case is identical
births, and restricting to B cannot increase the nonnegative pair counts.

Consequently the matched filtered signal has energy
\(2M\ell+o(H\ell)\). Its normalized correlations have the triangular
profile near zero and negative half-strength copies near ±qD;
the uniform residual is \(O_\epsilon(\ell^2H^{2/3+\epsilon})\)
before normalization. Mixed characteristic tests at
\(\lfloor t\ell\rfloor+jD+kqD\) retain the central triangle only
for \((j,k)=(0,0)\), and the two negative triangles only for
\((j,k)=(0,\pm1)\), since q→∞ and \(\ell\ll D\).
The lag-one test shows the ordinary frequency tends to zero, allowing
the rounding of \(t\ell\) as in the [one-window law](ramanujan_erdos52_critical_switch_echo_spectrum_20261211.md).
This proves the three-factor limit for the matched signal.

Finally, by Parseval the filtered errors have Fourier L² norm
\(o(\sqrt{H\ell})\). The difference of squared Fourier intensities
in L¹ is bounded by the error L² norm times the sum of the two signal
L² norms. After normalization by \(2M\ell+o(H\ell)\), the two energy
probability measures are therefore close in total variation. This
transfers every mixed test, including the moving phase marks, to Y.

The gain comes from separating a band-supported clipping error from a
two-row arithmetic error. A supremum bound on the full autocorrelation
alone cannot use the at-most-two overlap of those clipped bands.
No claim is made at \(q\ell\asymp H^{1/3}\).

## Exact finite replay

The following checks the signed clipping decomposition, the two band supports,
and the exact relocation of the matched comb on 48 finite cases. The
asymptotic norm estimates are analytical.

~~~js
function test(H,q,l){
 const J=H-1,hi=Math.floor(J*J/4),lo=hi-Math.floor(H**(4/3)),D=H+1;
 const inside=n=>lo<=n&&n<=hi;
 const actual=new Map(),B=new Map(),left=new Map(),right=new Map(),low=new Map();
 const add=(m,n,v)=>{const x=(m.get(n)||0)+v;if(x)m.set(n,x);else m.delete(n);};
 for(let j=0;j<=H-3;j++){
  const s=J-j,Q=Math.floor(s*s/4),e=s%2;
  if(Q+1<lo)break;
  for(let k=0;2*k+e<=s-2;k++){
   const p=Q-k*(k+e);if(p+1<lo)break;
   const b=p-j,d=p+1;
   if(inside(b)){
    add(actual,b,1);
    if(j<2)add(low,b,1);
    else if(inside(b+D))add(B,b,1);else add(right,b,1);
   }
   if(inside(d)){add(actual,d,-1);if(!inside(d-D))add(left,d,-1);}
  }
 }
 const filter=(o,a,b,k)=>{
  for(const [n,v] of a)for(let j=0;j<b;j++)for(let i=0;i<l;i++)add(o,n-j*D-i,k*v);
 };
 const target=new Map(),answer=new Map();filter(target,actual,q,1);
 filter(answer,new Map([...B].map(([n,v])=>[n-(q-1)*D,v])),1,1);
 filter(answer,new Map([...B].map(([n,v])=>[n+D,v])),1,-1);
 filter(answer,left,q,1);filter(answer,right,q,1);filter(answer,low,q,1);
 if(target.size!==answer.size||[...target].some(([n,v])=>answer.get(n)!==v))throw Error("telescoping");
 if([...left.keys()].some(x=>x>=lo+D)||[...right.keys()].some(x=>x<=hi-D))throw Error("boundary support");
 return target.size;
}
let cases=0,supports=0;
for(const H of [61,125,216,343,512,729,1000,1331])
 for(const q of [1,2,4])for(const l of [1,4]){supports+=test(H,q,l);cases++;}
console.log({cases,supports});
~~~

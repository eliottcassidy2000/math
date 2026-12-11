# Sharp all-\(p\) Fourier lift norms for the 3-adic Syracuse clock

**PROVED.** For normalized counting \(L^p\), the best uniform norm \(C_p\) of the phase-twisted geometric lift on primitive \(3\)-power frequencies is
\[
 C_p^p=\begin{cases}
 (2/3)^p+(1/3)^p,&1\le p\le2,\\[2pt]
 [\,3^{-p}+2(\sqrt7/3)^p\,]/3,&2\le p\le4,\\[2pt]
 [\,1+2\cdot3^{-p/2}\,]/3,&4\le p<\infty.
 \end{cases}
\]
The uniform value is sharp as the conductor grows, not necessarily at each finite conductor. The maximizing relative phase switches: the two harmonic pieces prefer anti-alignment for \(2<p<4\), whereas alignment wins above \(4\). Below \(2\), the norm is reached asymptotically by concentrating the input on one clock parity. This extends the [inherited second/fourth moments](collatz_power_two_primitive_energy_grh_20261208.md).

## Clock and mixed norms

Let \(Q=3^k,\ N=2\cdot3^{k-1},\ L=N/3\), \(k\ge2\). Put \(g(j)=e^{2\pi i\,2^j/Q} f(j\bmod L)\), for an arbitrary complex row \(f\), let \(Tg(j)=g(j-1)\), and set \(K=\sum_{a\ge1}2^{-a}T^a\). This phase multiplication is an isometry onto rows satisfying \(g(j+L)=\omega^{c(-1)^j}g(j)\) for a nonzero \(c\bmod3\), \(\omega=e^{2\pi i/3}\). The normalized resolvent \(W=\frac34(1-T^2/4)^{-1}g\) is a convex average of even shifts, hence \(\|W\|_p\le\|g\|_p\). Also \(Kg=\frac23 TW+\frac13 T^2W\). The two pieces rotate oppositely on a fiber of three marks \(j,j+L,j+2L\).

For two amplitudes \(a,b\ge0\) the fiber average at relative phase \(\theta\) is
\[
 \frac13\sum_{j=0}^2(a^2+b^2+2ab\cos(\theta+2\pi j/3))^{p/2}.
\]
The three cosines are the roots of the monic polynomial \(x^3-3x/4-\cos(3\theta)/4\). For distinct roots, differentiate the sum of \(\psi(x)=(a^2+b^2+2ab x)^{p/2}\) in the constant-root parameter \(\cos(3\theta)/4\): the result is the second divided difference of \(\psi'\). Its sign is the sign of \(p(p-2)(p-4)\), by the divided-difference mean-value theorem. Interior roots give positive squared magnitudes when \(ab>0\); endpoint ties and zero amplitudes follow by continuity. Thus alignment \(\cos(3\theta)=1\) wins for \(p<2\) or \(p>4\), anti-alignment \(-1\) wins for \(2<p<4\), and the phase is immaterial at \(2,4\).

The maximum fiber function is respectively
\[
 F_+(a,b)=\tfrac13[(a+b)^p+2(a^2-ab+b^2)^{p/2}],\qquad
 F_-(a,b)=\tfrac13[|a-b|^p+2(a^2+ab+b^2)^{p/2}].
\]
To average over the clock without losing the constants let \(G(A,B)=F_\pm(A^{1/p},B^{1/p})\). Homogeneity of degree one implies that the sign of the mixed second derivative of \(G\) determines concavity (nonnegative) or convexity (nonpositive); the Hessian kills the radial direction and there is only one transverse dimension. The sign of \(G_{AB}\) is the sign of \((F_\pm)_{ab}\). For \(F_+\), put \(Q_-=a^2-ab+b^2\); direct differentiation gives
\[
 (3/p)(F_+)_{ab}
 =(p-1)[(a+b)^{p-2}-Q_-^{(p-2)/2}]
       +\tfrac32(p-2)ab\,Q_-^{p/2-2}.
\]
This is nonnegative for \(p\ge2\) and nonpositive for \(1\le p\le2\). For \(F_-\) and \(p>2\), put \(Q_+=a^2+ab+b^2\). Its analogous derivative is
\[
 -(p-1)|a-b|^{p-2}
 + Q_+^{p/2-2}[Q_++2(p-2)(a+b/2)(b+a/2)]\ge0,
\]
because \(2(a+b/2)(b+a/2)\ge Q_+\) and \(\sqrt{Q_+}\ge |a-b|\). Extend to the boundary by continuity. Thus for \(p\ge2\), Jensen and the marginal \(p\)-norms of \(TW,T^2W\) give \(F_\pm(2/3,1/3)\|W\|_p^p\). For \(p\le2\), convex homogeneous \(G\) is subadditive, so the fiber bound is \(a^p+b^p\). These are exactly the three constants displayed.

For sharpness, define \(g\) on \(0\le j<L\) by constants on the two parities, then extend by the required opposite twists. Use constants \((1,0)\) below \(2\), \((1,-1)\) between \(2\) and \(4\), and \((1,1)\) above \(4\). With \(L\to\infty\), \(W-g\to0\) in normalized \(L^p\): for every fixed even shift only \(O(1)\) boundary indices per interval change, and the rest of the resolvent has geometric mass. Away from these boundaries, the two harmonic inputs to \(K\) give exactly the announced optimal fiber geometry, with the two parities exchanging their roles. This proves sharpness. It is an operator test over arbitrary lower rows, not an assertion that the actual Syracuse recurrence follows the extremizer.

## Consequences for the actual 3-adic geometric law

Let \(F_k\) be the primitive Fourier row of the independent geometric Syracuse offset modulo \(3^k\). In the inherited recurrence \(F_k=Kg\) take \(f=F_{k-1}\). Level one has \(|F_1|^2=1/3\). For every integer \(m\ge1\), multiplication by the number of primitive coordinates gives the unnormalized bound
\[
 \sum_{j\bmod 2\cdot3^{k-1}}|F_k(j)|^{2m}
 \le 2\,3^{-m}(1+2\cdot3^{-m})^{k-1}.
\]
In particular for fixed \(0<u<1/\sqrt3\) the number at conductor \(3^k\) of coefficients of modulus at least \(u\) is \(O_u(k^{\log_3(1/(3u^2))})\), by taking \(m=\lceil\log_3(2k)\rceil\). The coordinate count is polynomial in the level even though the full primitive deck is exponential. This use of *growing* moment order is different from the second/fourth-moment bounds.

Across all conductors an optional corollary uses [Tao's Proposition 1.17](https://www.cambridge.org/core/journals/forum-of-mathematics-pi/article/almost-all-orbits-of-the-collatz-map-attain-almost-bounded-values/1008CC2DF91AF87F66D190C5E01C907F): for every fixed \(A\), only levels \(k\le (C_A/u)^{1/A}\) can have a primitive coefficient at least \(u\). Taking the same \(m=\lceil\log_3(2(C_A/u)^{1/A})\rceil\) throughout this range gives
\[
 \log\bigl(1+\#\{\text{all primitive characters with modulus}\ge u\}\bigr)
     =o((\log(1/u))^2).
\]
Indeed the leading coefficient of \(\log^2(1/u)\) in the upper bound is at most \(2/(A\log 3)\), and \(A\) is arbitrary. This is a distribution corollary of the exact moment ladder together with the cited pointwise theorem, not an independent pointwise estimate, a prime-twist bound, or a Collatz convergence statement. The order-three sidecar is essential; deleting the fiber phase destroys the uniform norm gap.

Archive cues: [S63](session63_integral_observers_root_arrangements_20261025/README.md) separates integral phase information from magnitude-only recovery; [S135](session135_fractran_tm_structure_20261101/README.md) treats a clock as a specific coding, not a general dynamical equivalence; [S235](session235_arc_pair_models_20261109/README.md) keeps exact missing-pair semantics before changing aggregation. These are bridges for the choice of observable, not proof dependencies.

## Replay

Node: 51,840 phase comparisons, Jensen and parity checks, and explicit finite-conductor near-extremizers. The exact sharp constants follow from the proof, not the displayed numerical tolerances.

```js
const w=2*Math.PI/3;
function F(a,b,p,phi){
 let z=0;
 for(let j=0;j<3;j++)z+=Math.max(0,a*a+b*b+2*a*b*Math.cos(phi+j*w))**(p/2);
 return z/3;
}
function cp(p){return p<=2?(2/3)**p+(1/3)**p:p<=4?((1/3)**p+2*(Math.sqrt(7)/3)**p)/3:(1+2*3**(-p/2))/3}
let checks=0;
for(const p of [1,1.3,1.9,2,2.2,2.8,3,3.9,4,4.1,5.5,6,8,16,30])
for(let i=1;i<=12;i++)for(let j=1;j<=12;j++){
 const a=i/13,b=j/13,phi=p>2&&p<4?Math.PI:0,limit=F(a,b,p,phi);
 for(let k=0;k<24;k++){if(F(a,b,p,k*Math.PI/12)>limit+1e-10*Math.max(1,limit))throw Error("phase");checks++;}
 if(p<2&&limit>a**p+b**p+1e-10)throw Error("split");
 if(p>=2){
  const A=.463,B=.672;
  const L=F(((a**p+A**p)/2)**(1/p),((b**p+B**p)/2)**(1/p),p,phi);
  if(L+1e-9*Math.max(1,limit)<(limit+F(A,B,p,phi))/2)throw Error("concavity");
 }
}
for(const p of [1,1.5,2,2.5,3,4,5,8,16]){
 const N=2*3**9,L=N/3,g=[];
 for(let j=0;j<N;j++){
  let m=p<2?(j%2?0:1):(p>2&&p<4&&j%2?-1:1);
  const x=w*Math.floor(j/L)*(j%2?-1:1);
  g.push([m*Math.cos(x),m*Math.sin(x)]);
 }
 let out=0,inp=0;
 for(let j=0;j<N;j++){
  let x=0,y=0;
  for(let a=1;a<=40;a++){x+=g[(j-a+N)%N][0]*2**(-a);y+=g[(j-a+N)%N][1]*2**(-a);}
  out+=Math.hypot(x,y)**p;inp+=Math.hypot(...g[j])**p;
 }
 if(Math.abs(out/inp-cp(p))>0.002)throw Error([p,out/inp,cp(p)]);
}
console.log({checks});
```

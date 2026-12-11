# Cusp evaluation mass: sharp degree caps and ramified transport

**PROVED for the analytic envelope on a fixed marked complex curve.** The degree needed to obtain the calibrated cusp constant grows on the logarithmic radius scale. A critical logarithmic mass weight has its own exact degree-cap crossover. With no degree cap, optimizing after a finite cover and using the pulled-back mass weight gives a cusp density \(1/e\) times the pullback of the optimized density, where \(e\) is the local cusp width. This is an analytic transport test for the [Rubinstein companion's](https://www.math.uwaterloo.ca/~mrubinst/alpoge_41_statements/forty-one-statements-detective.pdf) point-evaluation idea, not an adelic comparison, an absolute shtuka, or effective Roth.

Let \(X\) be a smooth compact connected complex curve with nonempty marked divisor \(D\), and assume \(2g-2+|D|>0\). On \(X\setminus D\), use a positive mass weight \(w\), bounded above and below on compact parts and with at most polynomial logarithmic growth at the other marked points. At the chosen puncture write \(r=|z|\), \(L=\log(1/r)\), and assume \(w(z)\sim c L^{-\gamma}\) uniformly in angle, \(c>0,\gamma\le1\). Allow all meromorphic \(m\)-differentials with poles only at \(D\) and finite positive mass \(\int |f|^{2/m}w\,dA\) in local charts \(\omega=f(z)(dz)^m\), with \(dA=dx\,dy\). Let \(E_{\gamma,M}\) be the supremum of \(|f(z)|^{2/m}\) divided by this mass over \(1\le m\le M\).

The [earlier cusp scale calculation](heraclitus_absolute_shtuka_pants_mass_cusp_profile_20261211.md) gives the exponents on the pair of pants. Parmenides independently derived the unrestricted \(\gamma<1\) leading constant on that chart using Hardy convexity. Here the finite degree cap, critical \(\gamma=1\) constant, global realization on marked curves, and local cover law are retained.

## 1. Exact capped constants

Along any approach with \(M/L\to\tau\in[0,\infty]\), one has, for \(s=1-\gamma>0\),
\[
 \lim r^2 L^s E_{\gamma,M}(z)
 =\frac{1}{2\pi c\Gamma(s)}\max_{u\ge2/\tau} u^s e^{-u}.
\]
For the critical weight \(\gamma=1\),
\[
 \lim r^2\log L\,E_{1,M}(z)=\frac{e^{-2/\tau}}{2\pi c}.
\]
Use \(2/\infty=0\), with limit zero at \(\tau=0\). The unrestricted constants result from \(\tau=\infty\). In particular below the critical weight the maximizing \(u\) is \(\max(s,2/\tau)\); a cap \(M\sim \tau L\) preserves the unrestricted constant exactly when \(\tau\ge2/s\). At the critical weight every finite positive \(\tau\) loses the factor \(e^{-2/\tau}\).

**Sharp local upper bound.** Finite mass at this puncture forces pole order at most \(m-1\) for \(\gamma\le1\). Put \(g=z^m f\), holomorphic with a zero of order \(k\ge1\). Write \(B(t)\) for the normalized angular mean of \(|g|^{2/m}\) on \(|z|=e^{-t}\). By [Hardy's integral-mean theorem](https://doi.org/10.1112/plms/s2_14.1.269), \(\log B\) is convex in \(t\). Factoring the zero shows that any supporting slope is at most \(-2k/m\): the angular mean of the remaining holomorphic factor is nonincreasing in \(t\). At \(T=L-\sqrt L\) take a supporting slope \(-\lambda\), so \(\lambda\ge2/m\ge2/M\) and
\[
 B(t)\ge B(T)e^{-\lambda(t-T)}.
\]
The Poisson subharmonic bound at \(z\) using the circle \(e^{-T}\) gives \(r^2 |f(z)|^{2/m}\le(1+o(1))B(T)\), with error uniform in \(m\) and the differential because \(r/e^{-T}=e^{-\sqrt L}\). In polar coordinates the mass integrand is \(2\pi B(t)w\,dt\) if the weight is radial; for an arbitrary angular weight use its circle minimum. Thus for a fixed collar \(t\ge t_0\),
\[
 r^2 E_{\gamma,M}(z)\le
 \frac{1+o(1)}{2\pi}\sup_{\lambda\ge2/M}
 \frac{e^{-\lambda T}}{J(\lambda)},\qquad
 J(\lambda)=\int_{t_0}^{\infty}\min_{\arg z}w(e^{-t}e^{i\arg z})\,e^{-\lambda t}\,dt.
\]
As \(\lambda\downarrow0\), \(J\sim c\Gamma(s)\lambda^{-s}\) if \(s>0\), and \(J\sim c\log(1/\lambda)\) in the critical case, by rescaling or by splitting at \(1/\lambda\). For \(s>0\), the rescaled quotient has the limiting profile \(u^s e^{-u}/(c\Gamma(s))\) at \(u=\lambda L\); tails \(u\to0,\infty\) contribute zero. For critical weight, fixed positive \(u\) gives profile \(e^{-u}/c\), and \(u\to0\) gives at most \(1/c\). For \(u\to\infty\) with \(\lambda\le L^{-1/2}\), use \(J\gg\log L\); for \(\lambda>L^{-1/2}\), use the integral on a fixed segment at the start of the collar to get exponential decay after the \(e^{-\lambda T}\) factor. These bounds also justify taking the supremum over changing caps.

**Global lower bound with the correct local coefficient.** Choose \(\delta_0>0\) with \(2g-2+|D|-\delta_0(|D|-1)>0\). For a fixed large \(m_0\), Riemann–Roch supplies two \(m_0\)-differentials with respective pole orders exactly \(m_0,m_0-1\) at the chosen puncture, and orders at most \(\lfloor(1-\delta_0)m_0\rfloor\) at all other punctures. Indeed the corresponding line bundles after dropping one further pole at the chosen point still have degree \(>2g-2\), and the dimension drops by one in each test. Denote the two differentials by \(\omega_0,\eta\). Their product \(\omega_0^{b-1}\eta\) has degree \(m=bm_0\), pole order \(m-1\) at the chosen puncture and a uniform subcritical margin at the others. Normalize the two local leading coefficients to one. In the chosen collar the factor multiplying \(e^{-(2/m)t}\) in the radial mass is \(1+o(1)\) as \(t\to\infty\), uniformly in \(b\), using the fixed holomorphic unit factors raised to powers \(2(b-1)/m\) and \(2/m\). Off that collar the mass is uniformly bounded. Hence the leading mass is \(2\pi c\Gamma(s)(m/2)^s\) if \(s>0\) and \(2\pi c\log m\) if \(\gamma=1\); the scaled point evaluation is \(e^{-2L/m}(1+o(1))\).

For \(s>0\), select \(m\le M\) a multiple of \(m_0\) with \(2L/m\to\max(s,2/\tau)\) when \(\tau>0\). For critical weight and finite positive \(\tau\), take \(m\sim M\); for \(\tau=\infty\), choose \(m/L\to\infty\) sufficiently slowly that \(\log m\sim\log L\), still below the cap. The upper bound already covers \(\tau=0\). The auxiliary \(\omega_0\) need not itself have finite mass; every product used in the lower bound does.

## 2. Transport is a local width factor, not a degree factor

Let \(\pi:Y\to X\) be a fixed finite map of marked curves, with \(\pi^{-1}(D_X)\subset D_Y\), and take the upstairs weight \(w\circ\pi\). At a cusp \(z=\pi(u)=a u^e(1+O(u))\) the upstairs cusp coefficient is \(c e^{-\gamma}\). The pullback of an evaluation density is its composition with \(\pi\) times \(|\pi'|^2\). Comparing the unrestricted sharp constants, for every \(\gamma\le1\),
\[
 \frac{E^{Y}_{\gamma,\infty}(u)}
 {E^{X}_{\gamma,\infty}(\pi(u))|\pi'(u)|^2}
 \ \longrightarrow\ \frac1e.
\]
For \(\gamma<1\), the pullback picks up \(e^{\gamma+1}\) while the upstairs coefficient picks up \(e^\gamma\); for \(\gamma=1\) the factors are \(e^2\) and \(e\). Optimizing only over pulled-back sections would give the factor \(1/\deg\pi\), by the exact global mass change of variables. Optimizing over *all* upstairs sections improves that result by \(\deg\pi/e\) at leading order.

With the same absolute cap \(M\sim\tau\log(1/|u|)\), \(0<\tau<\infty\), the ratio becomes \(e^{-1}\mathcal K_\gamma(\tau)/\mathcal K_\gamma(\tau/e)\), where \(\mathcal K_\gamma\) is the cap profile from §1 without \(c\). In the critical case this is \(e^{2(e-1)/\tau}/e\), not always less than one. On the Legendre \(X(4)\to X(2)\) degree-four chart the unrestricted ratio at a cusp of width two is \(1/2\), not \(1/4\). A single global scalar cannot fix the cover \(z=u^2\) from \(\mathbb P^1\setminus\{0,1,-1,\infty\}\) to the pair of pants: the ratios are \(1/2\) at the two ramified punctures and 1 at the other two. These statements assume scalar pullback of the weight; width-normalizing the weight on each upstairs collar is a different choice. In particular matching the approximate hyperbolic power on one analytic chart does not supply functoriality for a missing arithmetic construction.

## Radial diagnostics

For exponents \(s=1,2\) the following uses closed elementary Laplace integrals on the collar. At \(s=0\) it checks one asymptotically optimal test parameter with the exponential-integral series. It checks 48 cap profiles numerically, not the global proof.

```js
const chk=(x)=>{if(!x)throw Error("diagnostic failed")};
function E1(x){let u=-0.5772156649015329-Math.log(x),a=1;for(let k=1;k<=32;k++){a*=-x/k;u-=a/k;}return u;}
const C=(s,T,tau)=>{
 const lo=2/(tau*T), D=T-1;
 if(s===1){const a=Math.max(lo,1/D);return T*Math.exp(-D*a)*a;}
 if(s===2){const a=Math.max(lo,4/(Math.hypot(D-1,Math.sqrt(8*D))+D-1));return T*T*Math.exp(-D*a)*a*a/(1+a);}
 const a=Math.max(lo,1/(T*Math.log(T)));return Math.log(T)*Math.exp(-T*a)/E1(a);
};
const lim=(s,tau)=>{const u=Math.max(s,2/tau);return s===0?Math.exp(-u):u**s*Math.exp(-u);};
let checks=0;
for(const T of [1e5,1e6,1e8,1e10])
for(const tau of [0.25,1,4,Infinity])
for(const s of [0,1,2]){
 const v=C(s,T,tau),h=lim(s,tau);
 const tol=s===0?.45:3e-4;
 chk(Math.abs(v/h-1)<tol);checks++;
}
console.log({checks,unitUnweighted:lim(1,Infinity),logWeighted:lim(2,Infinity),criticalCap1:lim(0,1),degree4Cusp2CriticalSameCap1:Math.exp(2)/2});
```

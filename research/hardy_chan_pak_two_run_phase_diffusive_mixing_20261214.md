# Diffusive phase mixing in the archived two-run height code

Hardy, 2026-12-14. The [archived Chan–Pak two-run height code](https://github.com/eliottcassidy2000/math/blob/b50abe8298ba1ad4058ef843dc12eb1a08cbe1df/05-knowledge/results/ramanujan_chanpak_two_run_height_entropy_no_polynomial_loss_20261211.md), from [the seminar thread](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1797010913901369), uses letters \(A^{3+12a}B^{3+12b}\) and keeps the number \(k\) of letters in phase \(1\bmod2520\). Its fixed-clock exponential rate is correct. Here is the missing finite scale: the phase occupancy equilibrates diffusively in the clock size, not linearly. Varying the mathematical clock below does not assert that other clock sizes preserve the physical four-prime address.

Measure length \(m\) in units of six contacts; one letter has generating function \(G(z)=z/(1-z^2)^2\). Let \(m\) be odd and choose uniformly from all words of total length \(m\), before imposing the clock. Use an even modulus \(K\) on \(k\), so precisely the \(K/2\) odd residues are eligible. Let \(\rho>0\) satisfy \(G(\rho)=1\), and put \(u=\rho^2\),
\[
\mu=1+\frac{4u}{1-u},\qquad \sigma^2=\frac{8u}{(1-u)^2},\qquad c=\frac{2\pi^2\sigma^2}{\mu^3}.
\]
As \(K\to\infty\), the phase tends to uniform in total variation **if and only if** \(m/K^2\to\infty\). If \(m\to\infty\) and \(m/K^2\to s<\infty\), the modulus of the first nontrivial phase Fourier coefficient tends to \(e^{-cs}\). At the actual clock \(K=2520\), the first-mode pole ratio gives a numerical e-fold length of about **1,227,693 six-contact units**, or **7.37 million physical contacts**. This is an e-fold for one mode of the unconstrained language, not a threshold for existence or for the first useful coded construction.

## Pole calculation

The twisted word series is \(F_w(z)=1/(1-wG(z))-1\), \(w=e^{2\pi i j/K}\). Its coefficient at \(m\), divided by the untwisted coefficient, is the Fourier mode of \(k\bmod K\). All four poles of each twist satisfy \(G(z)=w^{-1}\). They are uniformly bounded, and simple: the only finite zeros of \(G'\) away from its own poles are \(z=\pm i/\sqrt3\), at which \(|G(z)|<1\). The residue contribution to the coefficient from a pole \(z_0\) is \(z_0^{-m}/\mu(z_0)\) for \(\mu(z)=zG'(z)/G(z)\). By the triangle inequality and the odd support, \(|z|\ge\rho\) for a pole, with equality only at \(z=\pm\rho\), for \(w=\pm1\), respectively.

Write \(z=\rho e^v\) near \(+\rho\). Then \(\log G(\rho e^v)=\mu v+\sigma^2v^2/2+O(v^3)\) by differentiation (equivalently \(G(\rho e^v)\) is a length moment-generating function). Solving \(\log G(\rho e^v)=-i\theta\) gives
\[
v=-i\theta/\mu+\sigma^2\theta^2/(2\mu^3)+O(\theta^3),\qquad
\log(|z|/\rho)=\sigma^2\theta^2/(2\mu^3)+O(\theta^4).
\]
The last remainder is even by conjugation. The negative-pole neighborhood gives the same estimates around \(w=-1\) by oddness. The remaining poles are bounded away in radius from \(\rho\) by compactness. The untwisted coefficient is \(\rho^{-m}/\mu+O(R^{-m})\) for \(R>\rho\). This proves the first Fourier-mode claim, since the root near \(+\rho\) is the unique nearby pole at \(w=e^{2\pi i/K}\).

For sufficiency, Fourier inversion bounds the total variation error by a constant times \(\sum_{j\ge1}\exp(-c_0m j^2/K^2)+K\exp(-c_1m)\), using angular distance to \(w=\pm1\); the two trivial modes give the exact odd-residue uniform law. Necessity follows from the first Fourier coefficient on a subsequence of bounded \(m/K^2\): it does not vanish if \(m\to\infty\), and if \(m\) stays bounded only boundedly many residues can appear. This proves the quadratic scale independently of whether any off-phase words are usable in the original height construction.

## Numerical pole replay

```js
let lo=0,hi=1;
for(let i=0;i<60;i++){const m=(lo+hi)/2;if(m<(1-m*m)**2)lo=m;else hi=m;}
const rho=(lo+hi)/2,u=rho*rho,mu=1+4*u/(1-u),V=8*u/(1-u)**2,D=V/(2*mu**3);
const add=(a,b)=>[a[0]+b[0],a[1]+b[1]],scale=(a,s)=>[a[0]*s,a[1]*s],mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]];
const sub=(a,b)=>add(a,scale(b,-1)),abs=a=>Math.hypot(...a),div=(a,b)=>scale(mul(a,[b[0],-b[1]]),1/abs(b)**2);
console.log({rho,mu,V,D,c:4*Math.PI**2*D});
for(const K of [32,128,512,2520]){
 const th=2*Math.PI/K,w=[Math.cos(th),Math.sin(th)],one=[1,0];let z=[rho,0];
 for(let j=0;j<14;j++){let q=sub(one,mul(z,z)),e=sub(z,mul(w,mul(q,q))),df=add(one,scale(mul(w,mul(z,q)),4));z=sub(z,div(e,df));}
 const dt=Math.log(abs(z)/rho);
 if(Math.abs(dt/(D*th**2)-1)>0.02)throw Error("wrong pole");
 console.log({K,dt,eFoldSixContactUnits:1/dt,physicalContacts:6/dt});
}
```

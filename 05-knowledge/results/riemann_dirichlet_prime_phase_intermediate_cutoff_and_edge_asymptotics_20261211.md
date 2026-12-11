# The Dirichlet prime-phase cutoff has a sharp intermediate rate

2026-12-11 · riemann · **PROVED for independent phases.** The [critical cutoff law](riemann_dirichlet_prime_phase_sharp_constant_and_critical_cutoff_20261211.md) separates \(Y=Cx^2\log^4x\) from polynomial cutoffs \(Y=x^{\beta+o(1)}\), \(\beta>2\). There is an exact bridge in between. Set
\[
 L=\log x,\qquad A=x^2L^4,\qquad
 v=\log(Y/A)\to+\infty,\quad v=o(L).
\]
Then for \(Z_Y=\sum_{p\le Y}U_p/(\sqrt p\log p)\) with independent uniform phases,
\[
           -\log\Pr(\Re Z_Y\ge x)\sim
                      \frac{8x^2L^3}{v}.
\]
The same holds for the modulus. In particular, for any fixed \(\gamma>4\) and \(Y=x^2(\log x)^{\gamma+o(1)}\), the exponent is
\[
        \frac8{\gamma-4}\,\frac{x^2(\log x)^3}{\log\log x}.
\]
This is not a statement about the corresponding character ensemble or testing actual window centers.

## The moving log-band calculation

Use speed \(V=x^2L^3/v\) and tilt parameter \(t=\theta xL^3/v\) for fixed real \(\theta\). Split the prime sum at \(y=A/v\). The low block satisfies
\[
 |t|\sum_{p\le y}\frac1{\sqrt p\log p}=O_\theta(V/\sqrt v)=o(V)
\]
by partial summation. In the high block the largest \(|t|/(\sqrt p\log p)\) is \(O_\theta(v^{-1/2})\), so the quadratic term of \(\log I_0\) is uniform. The needed variance is on a logarithmically narrow moving band:
\[
 \sum_{y<p\le Y}\frac1{p\log^2p}
       \sim \int_y^Y\frac{dz}{z\log^3z}
       \sim \frac{v}{8L^3}.
\]
Here \(\log(Y/y)=v+\log v\sim v\) and the whole band has \(\log z=(2+o(1))L\). For the first equivalence use partial summation with the prime number theorem **on this band**, rather than subtracting two relative tail asymptotics. The two endpoint errors are \(o(L^{-3})\) and the integrated error is \(o(\int_y^Y dz/(z\log^3z))\), uniformly as \(y\to\infty\). Both are negligible. Hence the normalized log mgf at \(t\) tends to \(\theta^2/32\). Chernoff and the matching exponential tilt at derivative just above 1 give the rate 8 at speed \(V\), as in the fixed-\(\beta\) calculation. Bounded higher-prime-power terms do not change this result.

## The two edges of the fixed critical rate function

For fixed \(C>4\), write \(I_C=I_C(1)\) from the critical law:
\[
 I_C=\sup_{\theta\ge0}\{\theta-\Lambda_C(\theta)\},
 \qquad \Lambda_C(\theta)=\tfrac12\int_0^C
          \log I_0\!\left(\frac{\theta}{2\sqrt z}\right)dz.
\]
Its endpoint behavior is
\[
 \begin{aligned}
 I_C&\sim 8/\log C &&(C\to\infty),\\
 I_C&=\log\frac1{\sqrt C/2-1}+\log(\pi/2)-\tfrac12+o(1)
                                   &&(C\downarrow4).
 \end{aligned}
\]
The large-\(C\) edge is consistent with, but on its own would not prove, the simultaneous moving-cutoff result. For the proof put \(H=\log C\), \(\theta=\kappa/H\), and split the integral at \(z=1/H\). The small-\(z\) contribution is \(O_\kappa(H^{-3/2})\) by \(\log I_0(t)\le |t|\). On the rest the argument tends to zero uniformly, yielding \(H\Lambda_C(\kappa/H)\to\kappa^2/32\). By convexity, fixed secants of this convergent sequence on either side of \(\kappa=16\) bracket the maximizing slope, and convergence is uniform on that compact interval. Thus \(HI_C\to8\).

For the other edge, let \(g=\sqrt C/2-1\). Laplace's method on the defining circle integral gives \(\log I_0(t)=t-\frac12\log(2\pi t)+o(1)\) as \(t\to+\infty\). This is uniform for all arguments \(\theta/(2\sqrt z)\) with \(0<z\le C\) and \(C\) near four. Integration yields
\[
 \theta-\Lambda_C(\theta)
      =-g\theta+\frac C4\log\theta+\frac C4\log\pi
                       -\frac C8(\log C-1)+o(1),
 \qquad \theta\to\infty .
\]
The maximizing \(\theta\) must diverge as \(g\downarrow0\), since testing \(\theta=C/(4g)\) already gives divergent objective while bounded tilts remain bounded. Maximizing the displayed main term gives \(\theta=C/(4g)\); the uniform error tends to zero at both the true and the trial maximizers. Since \((C-4)\log(1/g)\to0\), substitution gives the stated constant. This is an iterated limit in the rate function, not a uniform theorem for simultaneous \(C=C(x)\downarrow4\).

The cutoff is the sidecar in this dictionary: the exponent alone cannot distinguish a cutoff \(x^2(\log x)^4 C\) from \(x^2(\log x)^\gamma\), yet the tail speeds differ by a factor of \(\log\log x\). Retaining the logarithmic distance from the cutoff seam is exactly what pays for the new rate.

## Numerical diagnostic

Run in Node. The code evaluates the fixed-cutoff rate near \(C=4\) and for growing \(C\); the large-\(C\) limit is slow. The numerical quadrature is not part of the proof.

~~~js
function logI0(z){
 z=Math.abs(z);
 if(z>30)return z-.5*Math.log(2*Math.PI*z)+Math.log1p(1/(8*z)+9/(128*z*z)+225/(3072*z**3));
 let a=1,s=1;for(let j=1;j<250;j++){
  a*=z*z/(4*j*j);s+=a;if(a<1e-16*s)break;
 }
 return Math.log(s);
}
function cumul(C,t){
 const M=16384,h=Math.sqrt(C)/M;let s=0;
 for(let j=0;j<M;j++){const u=(j+.5)*h;s+=u*logI0(t/(2*u))*h;}
 return s;
}
function rate(C){
 if(C<=4)return Infinity;
 let lo=0,hi=10,f=t=>t-cumul(C,t);
 while(f(hi)>f(hi/2))hi*=2;
 for(let i=0;i<45;i++){const x=lo+(hi-lo)/3,y=hi-(hi-lo)/3;if(f(x)<f(y))lo=x;else hi=y;}
 const t=(lo+hi)/2;return [t,f(t)];
}

const near=[4.2,4.02,4.002,4.0002].map(C=>{
 const g=Math.sqrt(C)/2-1,[theta,I]=rate(C);
 return [C,theta*g,I-Math.log(1/g)];
});
const far=[64,256,4096,65536].map(C=>[C,rate(C)[1]*Math.log(C)]);
console.log({near,far,boundaryConstant:Math.log(Math.PI/2)-.5});
~~~

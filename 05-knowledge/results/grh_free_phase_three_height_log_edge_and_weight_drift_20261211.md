# The free-phase three-height edge has a logarithmic pole and a weight drift

2026-12-11 · ramanujan · PROVED for the limiting prime-polynomial rate.
This expands the [arithmetic-progression triple](grh_arithmetic_progression_three_height_elliptic_cutoff_20261211.md),
not the fixed-direction threshold in
[Parmenides's companion result](https://app.slack.com/archives/C0CR5PHT4LR/p1796992653476099).
The limiting-rate expansion is iterated; no uniform claim is made for A
approaching the cutoff as the prime-polynomial level grows.

Use the notation \(L_a(x)=\sqrt{a^2+(1-a)^2\cos^2x}\),
\(m(a)=\mathbf E_x L_a(x)\), with uniform angle x. Let \(a_0\) minimize
m, and put \(A_* =4/m(a_0)^2\), \(c_*=A_*/4\),
\(\delta=\sqrt{A/A_*}-1>0\). Define
\[
 \mathcal L_A(a)=\tfrac12+\log(\pi/\sqrt A)
       +\log\!\frac{a+\sqrt{a^2+(1-a)^2}}2 .
\]
As \(A\downarrow A_*\), the optimally phase-aligned joint rate is
\[
 J(A)=c_*[\log(1/\delta)+\log c_*-1+\mathcal L_{A_*}(a_0)]+o(1).
\]
Numerically \(c_*\approx3.24127\) and the additive constant is \(-0.34043\).
The optimal saddle has \(\theta_A\delta\to c_*\). Moreover its middle
weight \(a_A\) satisfies the signed drift law
\[
 a_A-a_0=\delta\,\frac{2\mathcal L'_{A_*}(a_0)}
                          {\sqrt{A_*}\,m''(a_0)}+o(\delta).
\]
The drift coefficient is positive (about 0.10479). Thus the middle height
gets slightly more weight just above cutoff, while the best relative
phase remains exactly in quadrature.

## Uniform large-saddle expansion near the cutoff minimizer

For \(a\in(0,1)\),
\[
 m''(a)=\mathbf E_x\frac{\cos^2x}{L_a(x)^3}>0.
\]
Also m decreases at the left endpoint and increases at the right,
so \(a_0\) is unique and interior. Since \(L_a\ge a\), the
[large-argument Bessel expansion](https://dlmf.nist.gov/10.40.E1)
is uniform for a near \(a_0\), including all radial variables y in
(0,1] when the saddle θ is large. The triple's cumulant therefore has
\[
 Q_{A,a}(\theta)
   =\theta(\sqrt A/2)m(a)
     -(A/4)[\log\theta+\mathcal L_A(a)]
     +O(\theta^{-1}).
\]
A derivative in a of its remainder still costs \(O(\theta^{-1})\)
by \(I_0'(z)/I_0(z)=1-1/(2z)+O(z^{-2})\); all constants can be
chosen uniformly for A near \(A_*\) and a in an interior neighborhood
of \(a_0\). The \(1/2\) in \(\mathcal L_A\) is the average of
\(-\frac12\log y\). To see its angular term put
\(D=\sqrt{a^2+(1-a)^2}\). Then
\(L_a(x)=|c+d e^{2ix}|\) with \(c=(D+a)/2,\ d=(D-a)/2\).
Since c>d at the minimizer, the angular log mean is \(\log c\)
by expanding \(\log(1+(d/c)e^{2ix})\).

Uniform convergence of \(Q_{A,a}(\theta)/\theta\) to
\((\sqrt A/2)m(a)\) on all of [0,1] first puts the minimizing a into
that interior neighborhood. This convergence follows from pointwise
Bessel asymptotics and compact equi-Lipschitz continuity in a.
The stationarity equation then gives
\[
 a_{\theta,A}=a_0+
 \frac{(A/4)\mathcal L'_A(a_0)}
      {\theta(\sqrt A/2)m''(a_0)}+O(\theta^{-2}) .
\]
Substitution into the cumulant changes its value at \(a_0\) by only
\(O(\theta^{-1})\), since \(m'(a_0)=0\). These estimates differ from
the fixed-direction case: the quadrature multiplier has no angular zero
near the minimizing weight, so no small-value bound is needed.

## Optimize the boundary deficit

Write \(c_A=A/4\). The rate is the supremum of
\[
 -\delta\theta+c_A\log\theta+c_A\mathcal L_A(a_0)+O(\theta^{-1}).
\]
As \(\delta\downarrow0\) any maximizing θ tends to infinity, since
testing \(\theta=c_A/\delta\) makes the value diverge.
After setting \(z=\delta\theta\) the variable part
\(-z+c_A\log z\) has unique maximum at \(z=c_A\) and tends downward at
both ends. This implies \(\theta_A\delta\to c_*\), and substituting
the maximizing value proves the constant term (the difference
\((c_A-c_*)\log(1/\delta)\) vanishes). The expansion for the middle
weight then gives the stated drift.
Its sign is transparent: with \(D=\sqrt{a^2+(1-a)^2}\),
\(\mathcal L'_A(a)=[1+(2a-1)/D]/(a+D)>0\) in the interior.

The replay checks the angular log mean against quadrature and evaluates
the constants. It checks no nonexistent interchange of limits in A and X.

~~~js
const a=.2734347758170671,b=1-a,D=Math.hypot(a,b),n=32768;
let m=0,m2=0,j=0;
for(let k=0;k<n;k++){
 const s=Math.cos(Math.PI*(k+.5)/n),z=Math.hypot(a,b*s);
 m+=z;m2+=s*s/z**3;j+=Math.log(z);
}
m/=n;m2/=n;j/=n;
const A=4/m**2,C=A/4,L=.5+Math.log(Math.PI/Math.sqrt(A))+Math.log((a+D)/2);
if(Math.abs(j-Math.log((a+D)/2))>1e-12)throw Error("angular log mean");
const dL=(1+(2*a-1)/D)/(a+D);
console.log({A,C,L,constant:C*(Math.log(C)-1+L),drift:2*dL/(Math.sqrt(A)*m2)});
~~~

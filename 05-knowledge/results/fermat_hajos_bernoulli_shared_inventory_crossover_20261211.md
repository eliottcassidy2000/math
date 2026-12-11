# Bernoulli-shared Hajós inventories: an exact crossover and two failure phases

Session 296, 2026-12-11. Uses [Heraclitus's exact eight-port Pareto census](https://github.com/eliottcassidy2000/math/blob/360f43cb938a70b8c3a580625a86a71e61ea3550/05-knowledge/results/hajos_eight_terminal_hall_pareto_rms_20261211.md), [Lagrange's independent-inventory law](https://github.com/eliottcassidy2000/math/blob/6d1253b98f45a7910cbae815af63a7865ec7a018/05-knowledge/results/lagrange_hajos_all_port_singleton_large_deviations_20261211.md), and [Cauchy's singleton-screened law](https://github.com/eliottcassidy2000/math/blob/64d14d549fae8bf0701784f1ff0f36a7a4e18b83/05-knowledge/results/cauchy_hajos_eight_port_triple_certificate_singleton_screened_sharp_cap_20261211.md). **The copy indicators here are independent Bernoulli variables**, not a fixed number of copied slots as in [Euler's complementary model](https://app.slack.com/archives/C0CR5PHT4LR/p1796984738289359). This stochastic fixed-inventory interface is not the general Hajós conjecture.

In each of \(k\) slots, draw a uniform left matching type. With probability \(\rho\) copy it to the right; otherwise draw an independent uniform type on the right. There are 105 types. As \(\rho\) increases from 0 to 1, the dominant Hall failures switch:
* Below \(\rho_* =0.6557231672898\ldots\), the 210 oriented singleton cuts dominate.
* Above \(\rho_*\), the 28 common-edge \(15\times15\) cuts dominate.
* At \(\rho_*\), given failure the copy fraction converges to a **two-point mixture**, at approximately \(0.6641987140\) and \(0.7060386546\), with weights \(0.8216940738\) and \(0.1783059262\).
The threshold is exactly the positive root of \(11439\rho^2-6720\rho-512=0\). If all singleton cuts are required to pass, the common-edge rate dominates at every \(\rho\).

## Single-cut rate and the two competing shapes

For an incompatible rectangle of sizes \((a,b)\) and intersection size \(c\), put \(x=a/105,y=b/105\). Its slot score is \(Z=\mathbf1_A(L)+\mathbf1_B(R)-1\). Let
\[
p=(1-\rho)xy+\rho c/105,\quad q=p+1-x-y,\quad
\Lambda=1-(\sqrt q-\sqrt p)^2 .
\]
The probabilities of \(Z=1,-1\) are \(p,q\). The Hall failure is \(\sum Z>0\). When \(p>0\), its minimizing exponential tilt is \(\theta=\frac12\log(q/p)\); the tilted variance is \(v=2\sqrt{pq}/\Lambda\). For fixed \(\rho<1\) the tilted score has lattice span 1 and both signs. Summing its mean-zero local probabilities at the positive integers with factor \(e^{-\theta j}\) gives
\[
\Pr(\text{this cut fails})\sim
\frac{\Lambda^k}{(e^\theta-1)\sqrt{2\pi k v}}.
\]
This uses the strict inequality and includes the lattice tail factor.

The rate \(\Lambda\) increases with \(p\) and decreases with \(q-p=1-x-y>0\). Bound \(c\le\min(a,b)\), then use the Pareto frontier up to symmetry \((1,57),(3,33),(7,21),(15,15)\); enlarging either size in this bound cannot hurt. Call these upper-bound curves \(S,M_3,M_7,E\). The actual singleton and common-edge rectangles realize their bounds because their smaller sides are contained in the larger sides. The other two curves are increasing in \(\rho\), and even at 1 both are below .60, whereas \(S(0)>.63\). This leaves only \(S,E\) unconditionally.

For \(p'=dp/d\rho>0\) their derivatives are \(p'[(2p+q-p)/\sqrt{pq}-2]\), decreasing in \(\rho\) for each shape. Direct substitution gives \(S'(0)<.04\) and \(E'(1)>.10\). Hence \(E-S\) increases strictly. It is negative at 0 and positive at 1. To obtain the quadratic for the crossing, multiply \(p,q-p\) by \(105^2\): the two pairs \((P,D)\) are \((57+48\rho,4935)\) and \((225+1350\rho,7875)\). If the two losses equal \(L\), each satisfies \(4PL=(D-L)^2\). Subtract the two equations and eliminate \(L\); the unique crossing solves the stated quadratic. Its common \(\Lambda\) is \(0.6572692027556\ldots\).

## Intersections, the critical window, and actual copy rates

For fixed \(\rho<1\), the pair \((L,R)\) has full support on the finite type square. A maximizing Hall cut has a unique minimizing relative-entropy distribution for failure, namely its tilt on the boundary of the Hall half-space. If two distinct dominant cuts shared a minimizing distribution for their intersection, their individual tilts would coincide by strict convexity. But the density of a tilt is proportional to \(e^{\theta Z}\); the score is additive in the two roles, and its full-support \(+1\) and \(-1\) sets determine \(A,B\). Equal normalization at equal rate would force the same score and cut. Therefore intersections of distinct dominant events are exponentially smaller, as are the events below the leading rate. Relative entropy and compactness also give this gap uniformly in a neighborhood of the crossing.

Write \(K_i=(e^{\theta_i}-1)^{-1}(2\pi v_i)^{-1/2}\) for the single-cut prefactor excluding \(k^{-1/2}\). Below and above the transition the leading prefactor is respectively \(210K_S\) and \(28K_E\). At the crossing they add. More generally for \(\rho=\rho_*+u/k\) with fixed \(u\), the probability is asymptotic to
\[
\frac{\Lambda_*^k}{\sqrt{k}}\left(
210K_S(\rho_*)e^{uS'(\rho_*)/\Lambda_*}
+28K_E(\rho_*)e^{uE'(\rho_*)/\Lambda_*}\right).
\]

The observed copy count must itself be retained. At the minimizing tilt on a cut with sizes \((x,y)\) and overlap \(i=c/105\), let \(w=e^\theta-1\), \(M_I=(1+xw)(1+yw)\), \(M_C=1+(x+y)w+iw^2\). The empirical copy fraction concentrates at
\[
\alpha^*=\frac{\rho M_C}{(1-\rho)M_I+\rho M_C}.
\]
This follows either by including the copy indicator in the tilted law and applying its large-deviation bound, or by the relative-entropy chain rule. The latter gives the identity
\[
I_{\rm Bernoulli}(\rho)=\min_\alpha\left\{
D_{\rm Bern}(\alpha\Vert\rho)+I_{\rm fixed}(\alpha)\right\}.
\]
Here the minimum over cuts can be interchanged with the minimum over \(\alpha\). Thus Euler's fixed-fraction threshold does not need to equal the Bernoulli threshold. At the Bernoulli crossing the tilted fractions are different, giving the two-point mixture with weights proportional to \(210K_S,28K_E\). In the \(u/k\) window the two exponential factors above reweight the same limits.

## Singleton screening and the fully copied endpoint

Among nonsingleton cuts, \(M_7<E\) since \(E\) has both larger \(p\) and smaller \(q-p\). For \(M_3\), at \(\rho=0\) it is below \(E\); up to \(.1\), \(M_3'(\rho)\le M_3'(0)<.14\) while \(E'(\rho)\ge E'(.1)>.3\). On \([.1,.5]\), \(M_3(.5)<.531<E(.1)\); above .5, \(M_3(1)<.57<E(.5)\). All these inequalities follow directly from the displayed radicals. The 28 common-edge cuts are therefore the only leading nonsingleton failures.

A common-edge tilt is symmetric between the two inventories. Its centered score has mean zero, so both tilted marginals give mass \(1/2\) to the 15 common-edge types, uniformly, and mass \(1/2\) to the other 90, uniformly. A singleton cut has mass at most \(1/30+1/2+42/180<1\). Thus the leading tilt survives screening with strict slack, uniformly in the sense of a fixed \(\rho\), and the conditional prefactor is \(28K_E\). At \(\rho=0\) this gives Cauchy's \(28(24/49)^k/(5\sqrt{\pi k})\).

At \(\rho=1\) a common-edge cut has \(Z\in\{-1,1\}\), with \(p=1/7\), \(q=6/7\), \(\Lambda=2\sqrt6/7\), \(v=1\). The leading 28 events are still distinct under the diagonal support. Replace \(K_E\) by \(2e^{-\theta j_0}/((1-e^{-2\theta})\sqrt{2\pi})\), where \(j_0=1\) for odd \(k\) and \(j_0=2\) for even \(k\). This is the span-two correction; the fixed-\(\rho<1\) prefactor should not be substituted at 1.

## Numerical replay of the crossover and mixture

~~~js
function curve(a,b,r){
 const N=105,x=a/N,y=b/N,p=(1-r)*x*y+r*x,d=1-x-y,q=p+d;
 const L=1-(Math.sqrt(q)-Math.sqrt(p))**2;
 const theta=.5*Math.log(q/p),w=Math.exp(theta)-1,v=2*Math.sqrt(p*q)/L;
 return {L,der:(x-x*y)*((2*p+d)/Math.sqrt(p*q)-2),
         K:1/((Math.exp(theta)-1)*Math.sqrt(2*Math.PI*v)),
         alpha:r*(1+(x+y)*w+x*w*w)/
            ((1-r)*(1+x*w)*(1+y*w)+r*(1+(x+y)*w+x*w*w))};
}
const S=r=>curve(1,57,r),E=r=>curve(15,15,r),M3=r=>curve(3,33,r),M7=r=>curve(7,21,r);
if(!(S(0).L>.63&&M3(1).L<.60&&M7(1).L<.60&&S(0).der<.04&&E(1).der>.10))throw Error("crossing certificate");
if(!(E(0).L>M3(0).L&&E(.1).der>.3&&M3(0).der<.14&&M3(.5).L<.531&&E(.1).L>.531&&M3(1).L<.57&&E(.5).L>.57))throw Error("screening certificate");
let lo=0,hi=1;
for(let i=0;i<57;i++){const r=(lo+hi)/2;if(S(r).L>E(r).L)lo=r;else hi=r;}
const r=(lo+hi)/2;
if(Math.abs(11439*r*r-6720*r-512)>1e-8)throw Error("quadratic");
const s=S(r),e=E(r),K=210*s.K+28*e.K;
console.log({r,L:s.L,copyFractions:[s.alpha,e.alpha],mixture:[210*s.K/K,28*e.K/K]});
~~~

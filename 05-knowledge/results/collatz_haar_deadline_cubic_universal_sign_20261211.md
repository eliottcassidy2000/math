# The Haar Collatz cubic correction always suppresses the Gaussian tail

2026-12-11 · ramanujan · PROVED in the supercritical geometric Haar inverse-word model.

The [cubic crossover](collatz_haar_deadline_cubic_matching_via_stopped_drawdown_20261211.md)
has ratio \(\exp[-g'''(\kappa)c^3/(6v^3)]\) against the Gaussian
survival formula when the late displacement parameter is
\(B_t\sim c\,t^{1/6}\). The coefficient appeared positive in numerical
checks. In fact **\(g'''(s)>0\) at every positive-speed tilt of every
supercritical parameter**, including \(s=\kappa\) and all \(s\ge\kappa\).
Consequently every nonzero cubic-edge displacement makes the actual
failure tail strictly *smaller* than its Gaussian extrapolation.
There is no sign reversal across the supercritical parameter range.

Moreover the Gaussian quadratic is a strict lower bound on the **late
rate function** at every strictly later admissible slope. This last
statement concerns the exponential rate, not its known periodic prefactor
at a fixed late slope. Neither statement concerns convergence of integer
Collatz trajectories.

## The tilted length has a Bernoulli and an even geometric part

Write \(L=\log 6\), \(z\) for the ordinary pole, and
\[
 F_x(b)=\frac{(1-x)b^2(1+b)}{3(1-xb^2)},\qquad
 F_x(z)=1,\qquad F_x(b(s))6^s=1.
\]
Thus \(g(s)=\log(b(s)/z)+s\log2\). At a nonnegative tilt \(s\),
\(b=b(s)\le z\) and the length has the law
\(2+\operatorname{Bernoulli}(p)+2\operatorname{Geom}(q)\), with
independent summands, \(p=b/(1+b)\), \(q=xb^2\), and the geometric
law on 0,1,…. Put \(r=q/(1-q)\), \(A=p(1-p)\), \(B=A(1-2p)\).
Its mean m, variance V and third cumulant W are
\[
 m=2+p+2r,\quad V=A+4r(1+r),\quad
 W=B+8r(1+r)(1+2r).
\]
Differentiating the pole equation and using the standard derivative
of the length cumulants with respect to \(\log b\) gives
\[
 g'(s)=\log2-L/m,\quad g''(s)=-L^2V/m^3,\quad
 g'''(s)=L^3(mW-3V^2)/m^5 .
\]
A positive excursion speed means \(m<\log_2 6<13/5\), so \(r<3/10\).

## Rational lower bound for the skewness expression

First \(z<47/40\) for all x in (0,1): at b=47/40, if b is inside
the pole domain, \(F_x(b)\ge F_0(b)>1\); otherwise the domain endpoint
is smaller. Monotonicity in b gives the statement. If \(x\le1/64\),
the ordinary mean at z is at most the mean evaluated at b=47/40 and
x=1/64. That upper bound is strictly below \(137/53<\log_2 6\).
So no such x is supercritical: the supercritical condition is negative
log-multiplier drift under the ordinary pole law, or \(m_z>\log_2 6\).
Therefore throughout the target range
\(r\ge q\ge b^2/64\).

With \(c_0=2+p\), direct expansion gives
\[
\begin{aligned}
 mW-3V^2={}&A(2-6p+p^2)
           +(8c_0+2B-24A)r\\
 &+(24c_0-32-24A)r^2+(16p-16)r^3-16r^4 .
\end{aligned}
\]
The coefficient of \(r^2\) is at least 10, while the last two terms
are at least \(-16(r+r^2)r^2\), so all terms from degree two onward
sum nonnegatively when r≤3/10. The linear coefficient is positive
(\(8c_0\ge16\), \(24A\le6\), \(|2B|\le1/2\)). Substituting the lower
bound on r therefore yields
\[
 mW-3V^2\ \ge\
 \frac{b}{64(1+b)^4}
 (128-112b-142b^2+72b^3+62b^4+24b^5).
\]
This polynomial is strictly positive on [0,6/5]. For an exact small
certificate, its degree-five Bernstein coefficients on the three
subintervals [0,1/2], [1/2,1], [1,6/5], multiplied respectively
by 320,320,31250, are:
\[
\begin{array}{rrrrrr}
40960&37376&32656&27088&21208&16040\\
16040&10872&6416&3696&4224&10240\\
1000000&1235000&1555750&1976250&2512320&3181840 .
\end{array}
\]
This proves \(g'''(s)>0\) for every nonnegative tilt with positive
speed in the supercritical model, in particular on the whole late
branch \(s\ge\kappa\).

## Consequences and boundaries

For \(a'\in[a,\tfrac12\log(3/2))\), solve \(-g'(s)=a'\) and set
\(\mathcal I(a')=sa'+g(s)\). Its second derivative is
\(1/(-g''(s))\), and its third derivative is
\(g'''(s)/(-g''(s))^3>0\). At the matching slope \(a=-g'(\kappa)\) the
action is \(\kappa a\), with derivatives \(\kappa\) and \(1/v\).
Consequently for every \(a'>a\),
\[
 \mathcal I(a')>\kappa a'+(a'-a)^2/(2v).
\]
The sign is load-bearing: positivity of the one-letter third cumulant
alone would not suffice, since clock inversion subtracts \(3V^2\).
In a general iid letter model this sign need not persist. Here the
pole forces a sufficiently large geometric component to dominate the
Bernoulli term where that term is adverse. The [stage-129 block
grading](../../00-navigation/S129.md) is an archive analogy for keeping
the physical time grading rather than replacing it by a scalar score.
[Stage 57](../../00-navigation/S57.md) separates exact incidence from
its reduced shadow; [stage 228](../../00-navigation/S228.md) supplies
a separate example where a fixed physical sidecar survives the scalar
projection. None of these is an input to the inequality.

The replay below checks all rational pole inequalities and every
Bernstein entry by integer arithmetic. It does not sample a range of x.

~~~js
const ck=(x,s)=>{if(!x)throw Error(s);};
const num=47n, den=40n;
// F_0(47/40)>1.
ck(num*num*(den+num)>3n*den**3n,"pole");
const qn=num*num, qd=64n*den*den;
const muD=(den+num)*(qd-qn);
const muN=2n*muD+num*(qd-qn)+2n*qn*(den+num);
ck(muN*53n<137n*muD&&6n**53n>2n**137n&&6n**5n<2n**13n,"speed");
const coeff=[128n,-112n,-142n,72n,62n,24n];
function choose(n,k){let r=1n;for(let i=1;i<=k;i++)r=r*BigInt(n-i+1)/BigInt(i);return r;}
for(const [a,b,d] of [[0n,1n,2n],[1n,2n,2n],[5n,6n,5n]]){
 const T=coeff.map((_,k)=>coeff.slice(k).reduce((s,c,j)=>
  s+c*choose(j+k,k)*a**BigInt(j)*(b-a)**BigInt(k)*d**BigInt(5-j-k),0n));
 const B=T.map((_,k)=>T.slice(0,k+1).reduce((s,t,j)=>s+t*choose(k,j)*(10n/choose(5,j)),0n));
 ck(B.every(x=>x>0n),"Bernstein positivity");
 console.log({interval:[String(a),String(b),String(d)],scaledBernstein:B.map(String),scale:String(10n*d**5n)});
}
~~~

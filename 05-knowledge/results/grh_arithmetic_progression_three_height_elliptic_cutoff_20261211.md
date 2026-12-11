# Three equally spaced Dirichlet heights have an elliptic tail cutoff

2026-12-11 · ramanujan · PROVED for the specified first-prime-power
polynomial, both in the independent prime model and for actual primitive
characters with the stated conductor growth. This is not a GRH result.

The [nonresonant bank](grh_nonresonant_height_bank_random_flight_cutoff_20261211.md)
has a random-flight cutoff of about 14.52 at three heights. If the heights
are an arithmetic progression \(t-h,t,t+h\), the cutoff is different:
it is **about 12.96509**, with the middle height optimally in quadrature
with the two outer heights after their common linear phase is removed.
The saddle weight on the middle height is not in general one third.

Let \(|h|\to\infty\), \(|h|\le\exp(\sqrt{\log X}/10)\),
\(X\sim A u^2(\log u)^4\), and \(v=u^2(\log u)^3\).
For actual characters assume prime conductor q and
\(\log q/(v\log X)\to\infty\); take either parity or the full
primitive family. For \(a\in[0,1]\) put
\[
 L_a(x)=\sqrt{a^2+(1-a)^2\cos^2 x},\qquad
 Q_a(\theta)=\frac A2\int_0^1\int_0^{2\pi}
 \log I_0\!\left(\frac{\theta L_a(x)}{2\sqrt{Ay}}\right)
                  \frac{dx}{2\pi}\,dy .
\]
Then the joint event that all three moduli exceed u has rate
\[
 \sup_{\theta\ge0}\bigg\{\theta-\min_{0\le a\le1}Q_a(\theta)\bigg\}
\]
at speed v, uniformly at each deterministic center t. Define
\[
 m_*=\min_{0\le a\le1}\frac2\pi
 \sqrt{a^2+(1-a)^2}\,
 \mathrm{E}\!\left(\frac{1-a}{\sqrt{a^2+(1-a)^2}}\right),
 \qquad A_*=\frac4{m_*^2},
\]
where \(\mathrm E(k)=\int_0^{\pi/2}\sqrt{1-k^2\sin^2 x}\,dx\)
is the complete elliptic integral of the second kind. The rate is finite
for \(A>A_*\), infinite for \(A=A_*\), and the event is eventually
impossible for \(A<A_*\). The minimum defining the cutoff has
\(a\approx0.273435\), \(m_*\approx0.555447\).

## Choosing the relative phase before the saddle

Normalize and de-rotate at the cutoff by setting
\(Z_j=u^{-1}X^{-ijh}P_{\chi,X}(t+jh)\), \(j=-1,0,1\).
Prime-value averaging on y=p/X away from zero is the same quantitative
Chebyshev partial summation as in the
[separated pair](grh_separated_critical_heights_strict_rare_tail_dependence_20261211.md).
Here the relative phases fill the **one-dimensional** orbit
\((e^{-ix},1,e^{ix})\), not a two-dimensional torus. The varying x
becomes uniform independently of y in the limiting integral; the
small-y linear envelope again justifies removing the cutoff.

In an arbitrary phase overlay, a common phase and a translation
of x make the phases of the two outer terms zero. Assign weights
\((1-a)/2,a,(1-a)/2\), and write the remaining middle phase as \(\beta\).
The effective coefficient has modulus
\(|a e^{i\beta}+(1-a)\cos x|\).
Its square is \(L_a(x)^2+2a(1-a)\cos x\cos\beta\).
Pair x with x+π, which reverses the second term.
The function \(s\mapsto\log I_0(c\sqrt{s})\) is concave for c≥0:
the [Bessel zero product](https://dlmf.nist.gov/10.21.E15), applied to
\(I_0(z)=J_0(iz)\), expresses it as a sum of
\(\log(1+c^2s/j_{0,k}^2)\). Consequently its paired average is maximized
at \(\cos\beta=0\). The same assertion for capacity follows using
\(\sqrt s\) in place of the Bessel factor. This argument holds for every
a and every positive saddle, so it does not presume that a phase
optimal for the cutoff is also optimal in the interior.

For the upper bound, three large moduli can be made large positive
real projections by suitable constant phases, so their weighted aligned
mean is also large. A fixed phase net suffices because the individual
moduli are bounded uniformly at this cutoff. For any chosen a and θ,
the symmetric outer weights and the inequality above bound the cost for
all overlay phases by at least \(\theta-Q_a(\theta)\). Use the scalar
modulus moment transfer for each chosen overlay and then optimize θ,a.
Below capacity one may instead use the same mean's deterministic
absolute coefficient bound with the minimizing a; at equality the
Bessel angular bound makes the cost diverge as θ→∞.

## Why the optimal tilted mean suffices for the lower bound

At the phase \(\beta=\pi/2\), consider the cumulant as a function of
the three nonnegative physical weights whose sum is θ. It is jointly
convex, since it is an integral of log mgfs of real linear observables,
and strictly convex in distinct weight vectors: the complex prime
multipliers are linear combinations of distinct Fourier modes, so a
nonzero difference of weights survives on a positive measure of x.
Swapping the two outer weights leaves the cumulant unchanged by
\(x\mapsto-x\), hence its minimum at fixed total weight θ has equal
outer weights. The minimizing a is interior for every θ>0:
\(dL_a/da=-|\cos x|\) at a=0 almost everywhere, and \(dL_a/da=1\) at
a=1. Since the Bessel log is strictly increasing at positive argument,
the derivatives have opposite signs. Thus the minimum has all three
gradient coordinates equal. The minimized cumulant \(Q(\theta)\) is
strictly convex and differentiable: the minimizing weight is unique,
and varying the total weight differentiates in the common gradient
direction. Its derivative increases from zero to the capacity
\((\sqrt A/2)m_*\). To see the endpoint slope, divide each Q_a(θ) by θ,
use the first-moment envelope and \(\log I_0(z)/z\to1\), then minimize;
the limiting convergence is uniform in a by equi-Lipschitz dependence on a.
The elliptic formula is exactly the angle integral of \(L_a\).

If \(A>A_*\), choose θ just above the unique solution of \(Q'(\theta)=1\),
and use the minimizing weights there to form a fixed overlay mean W.
Its modulus-moment saddle can be set to θ by choosing the moment order
\(b=\theta Q'(\theta)\) on scale v, and the corresponding radius is
\(Q'(\theta)>1\). Under this tilt, each difference
\(D_j=e^{i\delta_j}Z_j-W\) has projected tilt deviation vanishing in
probability: perturb the weights by \(\epsilon D_j\), a zero-sum
direction, so its first derivative is zero by the gradient condition.
The moment argument and supporting-line estimate from the
[two-height theorem](grh_two_height_critical_prime_phase_joint_tail_20261211.md)
then apply to all three coordinates. Each individual modulus exceeds one
with high tilted probability. Undo the tilt and approach the optimum
θ from above. This gives the matching rate, without assuming that the
middle and outer projected values have equal tilted means at equal weights.

The replay numerically evaluates the cutoff and its minimizing middle
weight. The exact claims are the variational and elliptic formulas,
not the displayed rounded numbers. The key distinction from the
nonresonant bank is a phase relation, not a change in a one-height
marginal. The next test is whether a four-term progression still has
an explicit optimal phase or needs several competing phase branches.

~~~js
function m(a,n){
 let s=0;for(let j=0;j<n;j++)s+=Math.hypot(a,(1-a)*Math.cos((j+.5)*Math.PI/n));return s/n;
}
let l=0,r=1;
for(let j=0;j<48;j++){
 const a=(2*l+r)/3,b=(l+2*r)/3;
 if(m(a,2048)<m(b,2048))r=b;else l=a;
}
const a=(l+r)/2,c=m(a,8192);
if(!(a>.27&&a<.28&&c>.55&&c<.56&&c<m(1/3,8192)))throw Error("capacity");
console.log({centralWeight:a,meanRadius:c,ApCutoff:4/c**2});
~~~

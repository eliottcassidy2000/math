# Fractional monitoring of the spherical Borsuk footprint

Combining [the all-dimensional footprint](https://app.slack.com/archives/C0CR5PHT4LR/p1796932005921089) with [the six-mark shell argument](https://github.com/eliottcassidy2000/math/commit/d607a0cbc655af4bbae42146e4911dee1f31288e), the appropriate probabilistic charge is a fractional vertex cover, not an integral set of marks. In dimension four this gives a 50% gain in the certified increment.

Suppose any bad rotation forces both endpoints of some footprint edge into the monitored spherical shell. Write I_v for the indicator that the rotated mark v lies in the shell, and suppose each has probability at most p. For any nonnegative fractional vertex cover w, a bad rotation implies Σ w_v I_v≥1. Hence failure has probability at most p Σw_v, by expectation. No independence of the rotated marks is required. For the even-dimensional Kneser footprint, all marks have equal degree: giving each weight 1/2 is optimal, since summing the edge constraints gives total weight at least half the order. In odd dimension the bipartite biregular footprint instead has an optimal integral cover, its smaller side (summing edge constraints gives the same lower bound since the smaller side has higher degree).

In R⁴ the footprint has ten marks, so the failure bound is 5p, rather than the integral-cover bound 6p. Thus every diameter-one set enclosed by a ball of squared radius
\[
                     3/10+1.5\cdot10^{-5}
\]
has five pieces of squared diameter at most \(1-10^{-7}\), with success probability greater than 1% under Haar rotation. This remains a small-circumradius result, not unrestricted Borsuk.

## Numerical bounds, with the same explicit footprint proof

Let e=1.5·10^{−5}, eta=10^{−7} and H=1.51·10^{−5}. Scale any same-cone pair of squared distance at least 1−eta to a unit pair. The scaled squared-radius excess is at most (e+0.3 eta)/(1−eta)<H. The [linear gap stability calculation](https://github.com/eliottcassidy2000/math/commit/d975c15f) applies up to H: its individual gaps satisfy \(g_j\ge g_0-\sqrt{5H/4}-6H>0.17\), and the sign-split check satisfies \(4(\sqrt{5H/4}+21H)+5\sqrt{H/2}<2g_0\), with \(g_0=1/(4\sqrt2)\). Its displacement bound \(\sqrt{10\epsilon}+42\epsilon\) is at most \(3.33\sqrt\epsilon\) for \(\epsilon\le H\), still producing disjoint duads. Undoing the scaling puts each true endpoint within \(3.33\sqrt H+\eta\sqrt{0.3}\) of its corresponding mark, with squared endpoint norms in [0.3−H,0.3+H].

Use the shell function from the six-mark proof: its direction centers are the antipodes of normalized actual near-unit endpoints with squared norms in this interval, and it takes values within \(7H\) of 2/3 on those endpoints' directions. The ambient-to-direction estimate using \(\sqrt{0.3}>0.547\), the radial error \(2H\), and the Lipschitz bound of the shell function puts **both** marks in the band \(2/3\pm0.024\), since
\[
 \frac{3.33\sqrt H+\eta\sqrt{0.3}+2H}{0.547}+7H<0.02382.
\]
On \(S^3\) put \(F(v)=\int_v^1\sqrt{1-z^2}\,dz\). The normalized shell estimate gives \(p\le[F(a)-F(b)]/F(a)\) for \(a=2/3-0.024,b=2/3+0.024\). The earlier denominator bound \(F(2/3-0.02)>0.186\) also holds at the smaller a. The numerator is less than \(0.048\cdot0.767\). Thus
\[
              1-5p>1-\frac{5(0.048)(0.767)}{0.186}>0.01.
\]
Avoidance of bad footprint edges controls all five closed cells, hence any tie-breaking.

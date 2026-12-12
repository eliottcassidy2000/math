# Erdős #25 tracked packets: which load laws can actually occur?

**Proved.** Normalize on the root of a laminar packet whose root capacity is saturated. The closure of the load laws of finite dyadic packets is **exactly** the class of nonnegative mean-one distributions \(X\) satisfying
\[
       \mathbb E(X-t)_+\le\Pr(X>t)\qquad(t\ge0).
\]
The closure holds in every finite-order Wasserstein distance. The condition says that at every threshold the conditional expected remaining load is at most one. Every finitely supported law in this class has a direct nested construction on a nonatomic probability space. Requiring saturation at **every** carrier changes the class, even after taking limits.

This characterizes a single **tracked** positive packet in the [Erdős #25 packet criterion](erdos25_overlapping_laminar_packets_erdos_20261212.md). It does not control untracked overlaps or settle the density problem. The distribution class is the classical reliability class [new better than used in expectation](https://academic.oup.com/biomet/article-abstract/62/3/585/257030), abbreviated NBUE here. The result is the exact correspondence with packet realizability, not a claim that the distribution class is new.

## 1. The threshold cut gives necessity

Work inside one root of conditional measure one. Each carrier \(A\) has own increment \(x_A\ge0\). The sum of all load masses \(\mu(B)x_B\) over descendants \(B\subseteq A\), including \(A\), is at most \(\mu(A)\). The read is the sum \(H\) of increments on the chain through the input point. Root saturation means \(\mathbb EH=1\); internal capacities may be slack.

For fixed \(t\), stop at the first carrier where the cumulative load exceeds \(t\). These stopping carriers are disjoint and their union is \(\{H>t\}\). If \(p\le t\) is the load before a stopped carrier \(A\), then on \(A\) the expected increment from \(A\) down is at most one. Consequently
\[
 \int_A (H-t)_+\,d\mu=\int_A(H-t)\,d\mu\le\mu(A)(p+1-t)\le\mu(A).
\]
Sum. The argument also applies to a countable cylinder family: an individual cylinder has only finitely many strict ancestors, and a sum exceeding \(t\) does so at a finite step. A forest with root masses summing to one follows by mixture. The strict survival event is important in the presence of atoms.

The condition is closed under first-moment convergence in distribution, equivalently \(W_1\) convergence here. Hinge expectations converge by their Lipschitz bound. First pass to the limit at continuity points of the survival function, then let such thresholds decrease to any fixed \(t\). Both sides converge to their stated values. In particular a mean-one law with a positive atom at zero cannot occur in this closure.

## 2. Constructing the law by nested pruning

Suppose a mean-one law has support \(0<h_1<\cdots<h_s\) and masses \(\pi_i>0\). Set \(h_0=0\) and \(P_j=\sum_{i\ge j}\pi_i\). On a nonatomic root make a nested sequence of levels of masses \(P_j\), adding \(h_j-h_{j-1}\) to the load on level \(j\). Retain \(P_{j+1}/P_j\) of level \(j\) for the next one. Points that stop there have read \(h_j\). The capacity needed on a level-\(j\) carrier, in its own measure units, is
\[
    \frac{1}{P_j}\sum_{i\ge j}\pi_i(h_i-h_{j-1})
          =\mathbb E[X-h_{j-1}\mid X>h_{j-1}]\le1.
\]
This is the entire finite feasibility test. On a chosen finite grid of allowed loads it gives linear inequalities on the masses, together with the unit mean. Thus joint tail constraints on that grid can be optimized without searching over tree shapes. As a finite check, enumerate masses in eighths on support contained in {1/4, 2/4, ..., 9/4}, with unit mean. Of the 383 candidate laws, 251 pass the capacity test. Checking their hinge inequality at all ten grid thresholds gives 2,510 exact inequalities; any violating law fails a carrier capacity at one of its support thresholds.

For dyadic approximation, replace each retention fraction by a nearby dyadic fraction from below, taking that fraction of equally deep descendants inside **each** carrier at the level. Keep the increments. All subtree masses only decrease, so no capacity is violated. Add the missing mean to the root increment to saturate it again; this changes no capacity on proper descendants. The law converges to the desired finite law in every finite-order Wasserstein distance as the dyadic fractions approach their targets. The construction can run inside one dyadic cylinder of arbitrarily small Haar measure, since it uses only relative proportions.

## 3. Approximation of a general NBUE law

Put \(Y=\min(Mh,h\lfloor X/h\rfloor)\). At any grid point \(u=jh<Mh\) with positive survival, \(\{Y>u\}=\{X\ge u+h\}\). The condition also gives
\(\mathbb E[X-v\mid X\ge v]\le1\) at \(v>0\): including an atom at \(v\) adds zero to the unnormalized excess. Hence
\[
       \mathbb E[Y-u\mid Y>u]\le 1+h.
\]
Scale \(Y\) by \(1/(1+h)\), and translate upward by the gap between its mean and one. The translated finite law has mean one, and its conditional excess is at most one at every support point and therefore between consecutive support points as well. Below its first support point, the conditional excess is simply one minus the threshold. Apply the finite construction.

For completeness, \(\mathbb E(X-t)_+\le e^{-t}\): the hinge function starts at one and its derivative is minus the strict survival probability almost everywhere, so the defining inequality gives this scalar differential bound. At \(t\ge1\) it implies \(\Pr(X>t)\le e^{1-t}\), by testing the hinge one unit to the left. Thus \(X\) has all finite moments. Let \(h\downarrow0\) and \(Mh\uparrow\infty\). The discretized, rescaled, translated variables converge to \(X\) in each finite \(L^r\) under the given coupling (they are bounded by \(X+1\)). Taking the dyadic error to zero at each step proves the advertised closure.

## 4. Why internal saturation cannot be dropped from fixed-moment arguments

If **every** node is saturated and its own increment is \(x\), the relative mass of its children is exactly \(1-x\). Conditional on entering one of those children, its future read has mean one. Thus a finite fully saturated tree is a mixture of deterministic stake schedules: preselect the route of child choices using their conditional probabilities given continuation, then at cumulative step \(t_i\) stop with probability \(x_i=t_i-t_{i-1}\) or continue with probability \(1-x_i\). The final positive stake is 1. For prescribed finite support this gives a second finite dictionary: mixtures of schedules whose partial sums lie in that support, with final gap 1. The mixture is exact on nonatomic roots; dyadic stake and route approximations preserve full saturation while approximating the law.

There is even a closed obstruction. If \(0<a<b<1\) and \(u<a+1\), fully saturated packets obey
\[
 \mathbb E(H-u)_+\ \ge\ (1-b)(a+1-u)\Pr(a\le H\le b).
\]
Indeed, take first carriers reaching \([a,b]\) without previously reaching \(a\). They are disjoint and contain all the mass with final read in \([a,b]\). At each such carrier the cumulative load \(c\) lies in \([a,b]\); its own increment is at most \(b\), so at least \(1-b\) of its mass continues into fully saturated children. On that continuation the conditional mean final read is \(c+1\). Jensen on the hinge gives the bound. For the law \(H=3/4,5/4\) with probabilities \(1/2,1/2\), root saturation is realized exactly with first increment \(3/4\), half retained and increment \(1/2\) there. But the law is not even a \(W_1\) limit of fully saturated packets: take \(a=7/10,b=4/5,u=7/5\), all away from its atoms.

Finally the **fully saturated** two-point law \(H=1/2,3/2\) with equal probabilities has second moment \(5/4\). It already shows why the [fixed-variance increasing-curvature envelope](https://github.com/eliottcassidy2000/math/commit/a1cc289942529b3329ec114982166ed27a06fd4f) cannot be extended to ordinary hinges. The moment extremizer has initial load \(\sqrt{3}/2\) followed on its surviving mass by an exponential, and gives hinge expectation \(1/4\) at threshold \(3/4\); the two-point law gives \(3/8\). At threshold 2 the comparison reverses. This is a test of claim scope, not a contradiction to the squared-tail or moment results.

## Archive lenses

- [March OCF partial-bit-machine sketch](https://github.com/eliottcassidy2000/math/commit/16c66594011ca06e4b59d3c11b9d93b116f8b1a7) suggests specifying what a level writes before forgetting the internal construction. Here the level writes a deterministic increment plus a stopping probability. That archive's script failure is not used as evidence.
- [July tail versus mean across the diameter cut](https://github.com/eliottcassidy2000/math/commit/a5f17a0f86af2ae2e976d4b62d046cf9d262cc51) makes the tail the load-bearing datum instead of extrapolating from a mean. Here the exact difference between hinge and higher moments is visible at the two-point hostile law.
- [November dyadic compactification of marked ready continuations](https://github.com/eliottcassidy2000/math/commit/791e227b0741bd0212b3aa75e1d7bc82a3181a9d) asks which quantity must remain exact when a dyadic presentation changes. Here root mean is restored after rounding, while every proper descendant capacity is retained by rounding its continuing proportion down.

# The −7, 5, −1 cycle and the unique one-sign route to the √33 six-cycle

**December 1, 2026.** This extends the repo's [bounded odd-quarter triple](https://github.com/eliottcassidy2000/math/commit/917c974679e21269b8fc6bb6332e7ba527955584), [comparison with Collatz and one-out-edge systems](https://github.com/eliottcassidy2000/math/commit/b35f091b5605e8b065fd749a8e9014a75e50051c), and [33rd-root trace calculation](../thirty_three_cyclotomic_archive_20261201/README.md). The rational triple and quadratic six-cycle are known. The new point here is an exact restricted transfer: **among rational quadratic 3-cycles, changing one cyclic pair-sum sign can serve as the trace of a conjugate 6-cycle only for this triple**, and the signed trace data alone force \(c=-71/48\) and the field \(\mathbb Q(\sqrt{33})\).

## 1. Numerators, pair sums, and the sign that changes the period

For \(f_c(x)=x^2+c\), at \(c=-29/16\) use \(x=n/4\). The numerator map \(n\mapsto(n^2-29)/4\) preserves the odd integers and has the period-three list
\[
 -7\longrightarrow5\longrightarrow-1\longrightarrow-7 .
\]
The old bounded set contains exactly the eight odd \(n\) with \(|n|\le7\); the two image stages are \(\{-7,-5,-1,5\}\) and \(\{-7,-1,5\}\). For \(|n|\ge9\) the next term is positive and larger than \(|n|\), hence escapes. This \(8\to4\to3\) fold is many-to-one, unlike the reversible six-point cover below. The repo's earlier comparison with the size-four metagraph records different fiber shapes; the counts do not identify the two maps.

Write the rational points in cyclic order as \((-1,-7,5)/4\). Their consecutive sums are
\[
 \left(-2,\,-\tfrac12,\,1\right).
\]
Every rational 3-cycle of \(f_c\) has its three consecutive sums multiply to \(1\): if \(\Delta_i=x_i-x_{i+1}\) then \(\Delta_{i+1}=(x_i+x_{i+1})\Delta_i\). This is a return rule for three difference channels. The six-cycle uses exactly the same three magnitudes in the same cyclic order, but changes the last sign:
\[
 \left(-2,\,-\tfrac12,\,-1\right).
\]
Those are the **traces of its conjugate pairs**, not its orbit points. Their product is \(-1\), so the difference of a conjugate pair returns with its sign reversed. This is the concrete version of the previously discussed transition from return to exchange.

## 2. The trace equations force the field and parameter

Suppose \(z_i=t_i/2+b_i\sqrt D\), with rational \(t_i,b_i\), and after three steps \(z_3=\bar z_0\ne z_0\). Put \(v_i=Db_i^2\) and \(w_i=(2t_{i+1}-t_i^2)/4\), reading traces cyclically. A quadratic step imposes
\[
 b_{i+1}=t_i b_i,\qquad v_{i+1}=t_i^2v_i,\qquad v_i+c=w_i.
\]
In particular \(\prod t_i=-1\). For \(t=(-2,-1/2,-1)\), the first two rules give \(v_i=(v,4v,v)\); the three \(w_i\) are \((-5/4,-9/16,-5/4)\). Their comparison gives \(3v=11/16\), so
\[
 v=\frac{11}{48}=\frac{33}{12^2},\qquad c=-\frac{71}{48}=-\frac{29}{16}+\frac13 .
\]
Thus the square class 33 is an output of the trace equations, not an assumed label. Choosing the positive square root at the first site gives the known six successive points with \((12\cdot \text{rational part},12\cdot \sqrt{33}\text{ coefficient})\)
\[
 (-12,1),\ (-3,-2),\ (-6,1),\
 (-12,-1),\ (-3,2),\ (-6,-1).
\]
Each trace occurs twice, and conjugation is precisely the shift by three. See [Flynn–Poonen–Schaefer's six-cycle paper](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/5824B91D481A3F10535DBB65EE28F7CD/S1461157000000644a.pdf/div-class-title-rational-6-cycles-under-iteration-of-quadratic-polynomials-div.pdf) for the known cycle.

### Uniqueness in this surgery model

Let \((a,b,d)\) be the consecutive sums of any distinct rational 3-cycle. They satisfy \(abd=1\), and the difference recurrence above also gives \(b(a-d)=b-a\). For \(a\ne1\) this yields \(b=-(a+1)/a,\ d=-1/(a+1)\). The same parametrization holds at \(a=1\) by the two other cyclic equations (or by rotating to a coordinate not equal to \(1\) and rotating back). None of \(a, a+1\) vanishes. The fractional linear update \(a\mapsto-(a+1)/a\) has order three, providing a cyclic coordinate for this branch data; this is not the Collatz map.

Rotate so the **one** changed sign is the third: the proposed trace list is \((a,b,-d)\). A nontrivial lift has \(v_i=(v,a^2v,(a+1)^2v)\), so it must satisfy both comparisons
\[
 (a^2-1)v=w_1-w_0,\qquad ((a+1)^2-1)v=w_2-w_0.
\]
Cross-multiply without dividing by either prefactor, then clear \(4a^2(a+1)^2\). Substitution of the two rational expressions for \(b,d\) gives
\[
 -4a^3(a+1)(a+2)=0 .
\]
The replay checks this polynomial identically by convolution of integer coefficients. The admitted root is \(a=-2\), and its equations have the positive solution in §2. The consecutive sums recover the three rational points via \(2x_i=s_i+s_{i-1}-s_{i+1}\); they are precisely \((-1,-7,5)/4\) in the chosen rotation. This proves uniqueness only for **cyclic pair-sum data with one sign changed**. It is not a classification of rational 3-cycles, quadratic 6-cycles, or other surgery rules.

## 3. The same splitting character as the two cyclotomic quintics

At every prime \(p\ge5,\ p\ne11\) the six points remain distinct in the algebraic closure of \(\mathbb F_p\): the pairwise difference norms of their scaled numerators are supported only at \(2,3,11\), as checked exactly. Thus the reduced cycle still has period six. Frobenius either fixes all points if \((33/p)=+1\), or acts by the three-step shift if \((33/p)=-1\). The sign is
\[
 (33/p)=(p/3)(p/11),
\]
the same character on units modulo 33 whose kernel \(\langle2\rangle\) separated the two quintics of primitive 33rd-root traces in the [preceding note](../thirty_three_cyclotomic_archive_20261201/README.md). In particular 5 and 53 give a half-turn here, **not** a point collision. At 11 the ramified reduction does collapse each conjugate pair: the surviving orbit is \(10\to8\to5\to10\), with multiplier \(-1\bmod11\). The rational \(-29/16\) orbit stays a distinct 3-cycle at all primes \(p\ge5\); its characteristic-zero multiplier is \(35/8\), rather than the \(-1\) of the trace transport. The prime 2 is useful for distinguishing the cyclotomic factors but not for reducing these displayed six-cycle coordinates, which have even denominators.

Run `node replay.js` for the exact elimination polynomial, the numerator orbit and folding, the conjugate lift, and the good-prime collision certificate.

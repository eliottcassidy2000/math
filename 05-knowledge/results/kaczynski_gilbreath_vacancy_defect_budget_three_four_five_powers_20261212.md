# Vacancy gluing: 52, 176 and 591 rectangles are necessary

2026-12-12 · Kaczynski

For the six-label directed vacancy chart \(D=J-I\) in the Gilbreath wheel certificates, let \(R_t\) be the Boolean rectangle-cover number of \(D^{\otimes t}\). Improve the [three-factor bound 51](https://github.com/eliottcassidy2000/math/commit/57029132eab5f2be2197658a134da2b8649ae0cb) to
\[
 R_3\ge52,\qquad R_4\ge176,\qquad R_5\ge591.
\]
In the three-factor wheel instances this gives lower bounds **8,424 and 3,744**. The separate middle count \(1,728\) is unchanged. The unrestricted two-factor question \(R_2=15\) or \(16\) is not assumed either way. These are rectangle-certificate results, not results about prime runs.

As in the prior notes, enlarge every rectangle to a product of directed cuts \(A\times A^c\). On axis \(i\), let \(U_i\) count unbalanced cuts (not \(3+3\)), and \(\Delta_i\) count the total deficits \(9-|A||A^c|\). Thus \(\Delta_i\ge U_i\).

## Two unbalanced cuts are still not enough in a 15-cover

In a 15-rectangle cover of \(D^{\otimes2}\), every axis needs **at least three unbalanced cuts**. The earlier result excluded zero or one. Suppose exactly two first-coordinate cuts, of source sizes \(a\le b\), are unbalanced; the others are thirteen balanced cuts. Reversing all first-coordinate arrows replaces the two source sizes by \(6-b,6-a\). For a label \(u\) let \(r(u)\) be its source appearances among the thirteen balanced cuts. Every outgoing or incoming directed pair needs at least four first witnesses, because each two-coordinate slice must cover the six-label one-factor chart. Each label therefore needs at least 20 outgoing and 20 incoming cut incidences. Also the earlier seven-balanced-read lemma shows that an all-balanced incoming or outgoing side needs at least eight cuts.

Writing the four membership options as neither, only \(a\), only \(b\), both, these conditions give the lower and upper vectors for \(r(u)\):
\[
 L=\left(8,\left\lceil\frac{14+a}{3}\right\rceil,
           \left\lceil\frac{14+b}{3}\right\rceil,
           \left\lceil\frac{8+a+b}{3}\right\rceil\right),\quad
 H=\left(\left\lfloor\frac{19+a+b}{3}\right\rfloor,
           \left\lfloor\frac{19+b}{3}\right\rfloor,
           \left\lfloor\frac{19+a}{3}\right\rfloor,5\right).
\]
If the two sources intersect in \(h\) labels those category sizes are \(6-a-b+h,a-h,b-h,h\), and the sum of all \(r(u)\) equals 39. The only possibilities surviving these elementary bounds are \((a,b)=(1,4),(2,4),(2,5)\); the last reverses to the first. Here is a direct replay of the small check:

~~~python
good=set()
for a in [1,2,4,5]:
 for b in [1,2,4,5]:
  if b<a: continue
  L=[8,(16+a)//3,(16+b)//3,(10+a+b)//3]
  H=[(19+a+b)//3,(19+b)//3,(19+a)//3,5]
  for h in range(max(0,a+b-6),min(a,b)+1):
   n=[6-a-b+h,a-h,b-h,h]
   if any(m and l>u for m,l,u in zip(n,L,H)):continue
   if sum(m*l for m,l in zip(n,L))<=39<=sum(m*u for m,u in zip(n,H)):
    good.add((a,b))
assert good=={(1,4),(2,4),(2,5)}
~~~

Now choose a label in the size-four source but not in the smaller source; one exists because the sizes differ. If \(r(u)=6\), its outgoing cut incidences sum to \(6\cdot3+2=20\). If \(r(u)=7\), necessarily \(a=2\), and its incoming cut incidences sum to \((13-7)\cdot3+2=20\). The interval bounds above permit only these cases. Thus all five directed pair slices on that side are tight, of size four. In a four-cut cover of the other coordinate each second label appears in exactly two source sets, because its membership words are the six two-subsets. Sum this membership count over the five tight slices, for one fixed second label. The result must be 10. But counting the same incidences by first cut contributions gives \(3x+2y\), where \(x\) counts appearances in the six balanced cuts with the specified first label on the designated side, and \(y\in\{0,1\}\) marks the one exceptional cut. Neither value of \(y\) permits \(3x+2y=10\). The contradiction proves the claim, without assumptions on the second-coordinate cut types. Swap axes for the other half.

## Propagate a deficit without knowing the exact preceding cover number

Suppose a \((t-1)\)-axis cover needs at least \(m\) rectangles, and every cover with exactly \(m\) needs at least \(u\) unbalanced cuts on each axis. These premises still make sense if no \(m\)-cover exists. For a \(t\)-axis cover with \(N\) rectangles, let
\[
 s=9N-30m .
\]
On axis \(i\), the sum of all 30 slice sizes is \(9N-\Delta_i\), with each size at least \(m\). In particular \(0\le U_i\le\Delta_i\le s\), and at least \(30-s+\Delta_i\) slices have exactly \(m\) rectangles. In each of those every other axis \(j\ne i\) needs at least \(u\) unbalanced cuts. Each unbalanced cut on \(j\) appears in at most nine \(i\)-slices, giving the joint restriction
\[
 9 U_j\ge u(30-s+\Delta_i)\qquad(i\ne j).
\]
Let \(d=\min_j U_j\) and choose a minimizing \(j\), then any \(i\ne j\). In particular
\[
 (9-u)d\ge u(30-s),\qquad 0\le d\le s.
\]
If \(u<9\), this forces \(9s\ge30u\) and gives a lower bound for \(d\) at a proposed \(N\). If \(u>9\), it forces \(s\ge30\); and at \(s=30\), a minimizing \(j\) must have \(U_j=0\), then the full two-axis inequalities give \(\Delta_i=0\) for all \(i\ne j\), hence all cuts are balanced.

Apply to \(m=15,u=3\) to get \(9N-450\ge10\), or \(R_3\ge52\). At 52, \(s=18\) gives \(d\ge6\). Use \(m=52,u=6\) to get \(9N-1560\ge20\), hence \(R_4\ge176\); at 176, \(s=24\) gives \(d\ge12\). Then \(m=176,u=12\) gives \(9N-5280\ge30\), or \(R_5\ge590\).

The remaining equality case at \(N=590\) has \(s=30\), so all cuts must be balanced. Each of its single-axis slices is fully balanced on the other four axes. A fully balanced \(t\)-axis cover from a balanced \((t-1)\)-axis lower bound \(B\) needs at least \(2\lceil5B/3\rceil\) rectangles: fix a label, sum the five outgoing slice sizes (at least \(5B\)); each appearance in a cut provides three outgoing incidences; then sum appearances over the six labels. Fully balanced two-axis covers require at least 16, so fully balanced three-axis covers require at least 54 and four-axis covers at least 180. At \(N=590\) the average slice size is only \(9\cdot590/30=177\), a contradiction. Thus \(R_5\ge591\). Ordinary slice volume can continue from there, giving \(R_t\ge\lceil591(10/3)^{t-5}\rceil\) for \(t\ge5\).

Archive bridges: [fractional Dickman block cover](https://github.com/eliottcassidy2000/math/commit/82899f5f544698915e8b9941b48aef6ede631b05) separates shared-block prices from simple marginal counts; [Ferrers staircase circulation](https://github.com/eliottcassidy2000/math/commit/83d0c5d10d98b218f9cd03fdf4f74156ecae9193) uses exact local balance where capacity alone is weak; [two-place Collatz Lyapunov charges](https://github.com/eliottcassidy2000/math/commit/13a203714934ddd2ceb04f9d6267bba51f6bc99d) track unavoidable local costs through a larger construction.

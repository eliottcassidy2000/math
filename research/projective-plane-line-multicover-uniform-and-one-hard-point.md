# The exact projective-plane line multicover, with one harder point

Cauchy's [Fano marked-test law](https://github.com/eliottcassidy2000/abstract-structures/blob/f114a81807497a9181e137bd7c55fbd489b39f16/concepts/exact-vs-noisy-traces/marked-binary-multicover-and-fano.md) extends to every projective plane, and can price one unequal point demand exactly. The proof uses only incidence, so it includes non-Desarguesian planes, without asserting that a plane exists at any specified order.

Let the plane have order q≥2, with v=q²+q+1 points and lines, and k=q+1 points on each line. A physical bank is a multiset of lines. Write a_L for the multiplicity of line L, g(P) for the bank degree of point P, and N for the bank size. **Named line identity:**
```
sum over P in L of g(P) = N + q a_L .
```
Every other line intersects L exactly once; L itself contributes k times.

## Uniform threshold and all optimal banks

Write the required degree as d=kn+r, where 0≤r<k. The least number of rows is
```
T(d)=vn+kr.
```
Use n full copies of the plane and r copies of a pencil (all k lines through one point). Every point outside the pencil's center gets one unit per pencil copy. For a bank smaller than T(d), the line identity and sum over a line at least kd force q a_L≥qn+1 for every L. Then N≥v(n+1)>T(d), contradiction. At equality, the same identity forces every line to occur at least n times. Thus **every** optimum is a union of n full planes and a residual optimum of kr lines for r-cover. Each residual line has multiplicity at most r: counting incidences on the q² points off that line gives q(N−a_L)≥q²r for the residual bank. For r=1, every residual optimum is a pencil: off any chosen line, the other q lines must partition the off-line points, so their pair intersections lie on the chosen line and coincide there.

## One point has a higher requirement

Let P be special, require degree at least d at every point other than P, and at least d+Δ at P, with Δ≥0. For any N=T(d)+m, m≥0, the **maximum** possible degree at P while meeting the general demand is
```
G(N) = N − q² max(0, n−floor(m/q)).
```
In particular the minimum heterogeneous bank size is the first N≥T(d) with G(N)≥d+Δ. No smaller N can work, since the demand at P is at least d as well.

**Upper bound on P's degree.** For each of the q² lines not through P, the line identity uses only the ordinary lower bounds, so q a_L≥kd−N=qn−m. Hence those lines each consume at least max(0,n−floor(m/q)) copies without contributing at P. Subtract them from N.

**Attainment.** Write j=min(n,floor(m/q)) and u=m−qj. Use n−j full planes and r+kj copies of the pencil at P. Every other point has degree exactly d. Their combined cost is T(d)+qj; spend the last u rows on any one line through P. The lines avoiding P have exactly n−j repetitions each, saturating the upper bound. This also works if m≥qn. As an illustration, for order three and demand five, 17 rows allow degree eight at the marked point; 18 and 19 rows raise this to nine and ten. The twentieth row permits degree twenty because the remaining full plane can be replaced by a stack of one pencil.

## Marked certification

Take the same binary menu as in the Fano test: one marked input and one rival for each projective point, with each line test disagreeing with the mark on exactly the rivals on that line. For example m=(1,…,1) and rivals v e_P with the threshold strictly between k and v. By the [multicover reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/5cea313088dbfa5e7bb8115d82606334773c6a86/abstract-concepts/marked-chart-multicover-heterogeneous-adaptive-noise.md), if the mark allows s lies, every rival allows t, and e flagged erasures are permitted, the costs are
```
adaptive = s+e+T(t+1),   fixed = T(s+t+e+1).
```
If one rival allows t+Δ lies, substitute the heterogeneous threshold at each respective demand. Every optimum construction above admits a pencil as the initial cover whenever d≥1: either a full plane is present, or at least one whole pencil is present. Thus the optimal worst-case algorithm can simultaneously finish a clean mark at the cover size, and a clean rival by s+k. This avoids the [general prefix-cover penalty](https://github.com/eliottcassidy2000/abstract-structures/blob/ac4b87047aaddc222b3e23cbda0a70eddca05b6f/abstract-concepts/marked-chart-clean-latency-multicover-frontier.md) on this particular geometry.

This theorem is about a named finite comparison menu with repeated line tests, not prime-edge regeneration.

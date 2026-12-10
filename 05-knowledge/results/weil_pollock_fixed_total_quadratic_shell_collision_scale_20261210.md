# The first quadratic-shell collision scale for fixed-total Pollock

December 10, 2026. The fixed-total problem has an [all-prime local support test](https://github.com/eliottcassidy2000/math/commit/768b99a043ca17d3e4d6b435ea7ee7f49bcf0883), [nonuniform singular-series sizes](https://github.com/eliottcassidy2000/math/commit/0f094c40da57ecfe28a0c9e903d20138d9513166), and a [real face-density calculation](https://github.com/eliottcassidy2000/math/commit/0c85f2205e6c9b00441273a15a25b72a4d25dfa2). None gives the near-minimum integer-shell resolution. Here the quadratic shells first lose separation at an excess of order \(s^{5/3}\), \(s\) being the mean adjusted index. The leading constant is sharp even for actual collisions between two different integer shells along a sequence of totals.

## Quadratic energy and exact size of the cubic remainder

For nonnegative tetrahedral indices \(i_j\) use the positive adjusted indices \(x_j=i_j+1\), so a target is \(V=(\sum_j x_j^3-S)/6\) with \(\sum_j x_j=S\). Fix \(S=5h+r\), \(0\le r<5\), put \(s=S/5\), and use centered coordinates \(y_j=x_j-s\). Then \(\sum y_j=0\). The balanced integer vector has r entries h+1 and 5−r entries h; call its target \(V_0\). Write
\[
 Q=\sum y_j^2=Q_0+2m,\quad Q_0=r-r^2/5,\quad C=\sum y_j^3,\quad
 C_0=r(5-r)(5-2r)/25,\qquad
 V-V_0=s m+(C-C_0)/6 .
\]
Indeed \(x_j=h+u_j\) gives \(\sum u_j=r\), and \(\sum u_j^2\equiv r\bmod2\) with minimum r. Hence \(m\) is a nonnegative integer, called the quadratic shell index.

For real centered y the exact bound is
\[
 |C|\le (3/\sqrt{20}) Q^{3/2}.
\]
For \(Q>0\), Lagrange multipliers on the sum-zero sphere show that each coordinate solves the same quadratic, so the stationary vectors have two distinct values. With multiplicity k for one value the absolute normalized cubic is \(|5-2k|/\sqrt{5k(5-k)}\); it is maximal at k=1 or 4. Thus every shell lies in the explicit interval centered at \(s m-C_0/6\) of radius \(Q^{3/2}/(2\sqrt{20})\).

## The integer shell endpoints attain that bound to O(Q)

Uniformly for each of the five residues r, and for all sufficiently large m with \(Q\ll s^2\) and \(\sqrt Q\le s-1\), there are actual positive-index vectors in the shell whose cubic sums are
\[
 C_+(m)=(3/\sqrt{20})Q^{3/2}+O(Q),\qquad
 C_-(m)=-(3/\sqrt{20})Q^{3/2}+O(Q).
\]
The latter condition on Q guarantees positivity of all adjusted indices; the construction below is independent of h.

Choose \(u_1=r+2T\) so \(y_1=2T+4r/5\) is within O(1) of the desired endpoint \(\pm\sqrt{4Q/5}\), on its inside. The remaining four u coordinates must sum to −2T. The four Hadamard sign rows reduce the exact norm requirement to a three-square equation:
\[
 U^2+V^2+W^2=N,\qquad N=r+2m-r^2-4rT-5T^2=Q-\tfrac54 y_1^2.
\]
Specifically the other four u coordinates are \((-T+U+V+W)/2,\ (-T+U-V-W)/2,\ (-T-U+V-W)/2,\ (-T-U-V+W)/2\). The parity for integrality is automatic from \(N\equiv T\bmod2\). Their squared norm plus \(u_1^2\) is exactly \(r+2m\).

There is always a residue class of T with bounded period making N legal for [Legendre's three-square theorem](https://isa-afp.org/entries/Three_Squares.html). To verify this uniformly, take \(c\equiv10r\bmod16\), and put \(E=r+2m-r^2+5c^2\), which is even. Then \(N\equiv E-5(T+c)^2\bmod32\). If \(E\not\equiv4\bmod8\), take \(T+c\) odd: \(N\bmod8\) is 1, 3, or 5. If \(E\equiv4\bmod8\) but \(E\not\equiv28\bmod32\), take \(T+c\equiv0\bmod8\), so \(N/4\) is 1, 3, or 5 mod 8. In the remaining case choose \(T+c\equiv2\bmod4\), making \(N\equiv8\bmod32\), of odd 2-adic valuation. None is of the excluded form. Choose a T in the chosen class on the inside of the endpoint; for large Q, \(N=O(\sqrt Q)\) and \(N\ge0\). The other four centered coordinates are \(-y_1/4+\epsilon_j\) with \(\sum\epsilon_j=0,\ \sum\epsilon_j^2=N\). Their linear cubic correction cancels, and the quadratic and cubic corrections are \(O(|y_1|N+N^{3/2})=O(Q)\). Changing \(y_1\) by O(1) from the real extremizer also costs at most O(Q). This proves the integer estimate for both ends.

## Sharp overlap and an actual collision

In the near-minimum range the half-width of shell m is \(m^{3/2}/\sqrt{10}+O(m)\), including both endpoint signs, while consecutive centers differ by s. The signed separation from the upper endpoint of m to the lower endpoint of m+1 is therefore
\[
 s-\frac{m^{3/2}+(m+1)^{3/2}}{\sqrt{10}}+O(m+1).
\]
Thus the first overlap of consecutive realized **convex hulls** occurs at
\[
 m_*=(5/2)^{1/3}s^{2/3}+O(s^{1/3})
\]
as s→∞, uniformly in r. The error follows from the derivative of the leading separation, of order \(s^{1/3}\) in the transition window. For m outside that window on the smaller side, the continuous upper bound alone excludes an earlier overlap; the appropriate endpoints on the upper side are present by the integer construction. Prior to the transition, the hull gaps also give genuine intervals of missing targets, not just a count estimate: for any y with positive adjusted indices, \(V-V_0\ge sQ/3-O(s)\) using \(\sum y_j^2(3s+y_j)\ge2sQ\). Any shell that could enter the transition region therefore has \(m=O(s^{2/3})\), where both continuous envelope endpoints are increasing in m. Faraway shells cannot fill the intervening gaps.

No collision between **different quadratic shells** can occur at an excess less than \(((5/2)^{1/3}-o(1))s^{5/3}\). If an excess is \(O(s^{5/3})\), the preceding bound first gives \(m=O(s^{2/3})\); then \(V-V_0=sm+O(s)\). Two distinct near-minimum shell indices differ by at least one, so they cannot reach a common target while both their radii sum to less than s.

For *actual* collisions at that sharp constant, take integer \(t\ge1\), \(s=20t^3-t\), \(S=5s\). Use the two centered vectors
\[
 (4t,-t,-t,-t,-t),\qquad (-4t,t+1,t-1,t,t).
\]
Their energies are \(20t^2,20t^2+2\) and their cubes sum to \(60t^3,-60t^3+6t\). Their targets agree because the increment in \(sm\) is exactly the decline in \(C/6\). The excess equals \(10s t^2+10t^3\), asymptotic to \((5/2)^{1/3}s^{5/3}\); all adjusted indices are positive. Thus the leading overlap constant is not an artifact of real convex hulls. For a general individual s the result predicts hull overlap, not that the two sparse integer value sets necessarily intersect at that point. Nor does this assert unique representations within a single shell or decide unrestricted five-tetrahedral coverage.

## Replay and three draws

The Hadamard construction was replayed in both signs for all r=0,…,4, m=200,…,6000, giving 58,010 certified centered vectors, each with the specified integer sum and squared norm. The exact collision family was checked for t=1,…,200. These checks do not substitute for the three-square theorem.

* [November integral norm-shell comparison](https://github.com/eliottcassidy2000/math/commit/48b8a901460a95312afa998932aacd361600f078): retain the integrality condition when passing to a norm model. The Hadamard half-denominators here are authorized by the exact norm parity.
* [Square-sum 3+1 face](https://github.com/eliottcassidy2000/math/commit/6fefb752893326bdef43ec2408244e49fd8287df): moving a small local pair can change the outcome while leaving the rest of the witness untouched. Here perturbing two equal coordinates by ±1 gives the neighboring quadratic shell with a controlled cubic correction.
* [Eisenstein band-barrier audit](https://github.com/eliottcassidy2000/math/commit/b263221ee37bc63f50761e0148e3530ab7095157): a real concentration picture alone cannot certify an integer threshold. Here the continuous extremum is followed by exact congruence repair and an explicit integer collision.

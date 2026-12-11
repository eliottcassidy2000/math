# The first skewed late-contact wall is at (log log y)^(3/2)

[Euler's Gaussian packet regime](https://app.slack.com/archives/C0CR5PHT4LR/p1796996571108519) assumes x/(log log y)^(3/2)→∞. At the boundary that scale is sharp for an **uncorrected** Gaussian wall. Put L=log log y, ε=1/log y, assume x~κ L^(3/2), κ>0, and define t,M by the same tilted integrals
```
 x = ε∫_(1/2)^1 e^(tz) dz,    M = ε∫_(1/2)^1 e^(tz) dz/z.
```
Let σ²=x/t². If M=m+1/2+uσ²+o(σ²) for fixed real u and integers m, conditional on the tail y T_y>x, only m and m+1 contacts above 1/2 survive. Their limiting log-odds, larger count against smaller count, is
```
                      u + 1/(12κ²).
```
In particular at the half lattice point the larger count is favored, not a fair tie. The true equal-weight wall occurs when u=−1/(12κ²). Such half points can be attained by choosing the real threshold x; M is continuous strictly increasing in x and its slope tends to 1.

## Packet proof, and a cubic extension below the boundary

In fact take x/L^(4/3)→∞ and x=O(L²). Uniformly for integers n with bounded d=n−M the unnormalized packet probability is
```
 (1+o(1)) exp(M−tx)/(2πM)
            · exp(−t²d²/(2x) + t³d³/(3x²)).
```
This is a local packet formula; do not sum the cubic exponential over an infinite range. In the subquadratic case the relevant packet mass is exhausted by the two integers bracketing M. The statement is for the late independent prime tail.

Here are details to control the relative error (particularly important when the leading integer term is exponentially small). Apply the [critical simplex packet proof](kaczynski_erdos50_critical_tail_prefactor_and_full_simplex_marks_20261211.md) with q=n−x of order x/L and n of order x. Its proof needed q→∞ and q²/n=O(1), which hold throughout this range. More explicitly, the simplex tilt has log q+q²/n+o(1) in probability, with second moments of the square-sum, cubic-sum, and slack errors O(1/n) uniformly for q²/n bounded; the squared tilted mean remains O(sqrt(n)). Thus the same Cauchy–Schwarz argument gives relative 1+o(1) for W(n)=ε^n q^n exp(q+q²/n)/(n!)² in the whole band x/(2L)≤q≤2x/L. The tilted low-jump error decays like a polynomial times e^(−t/4). The prime discretization and discarded-sum errors are smaller still; they are negligible even relative to a closest integer packet, whose fractional-lattice exponent is O(t²/x)=o(L). The fixed-tilt endpoint tests still exclude the two exterior ranges by exp(−Ω(x)).

Let F=log W using real n and Γ. The same Stirling calculation gives F(M)=M−tx−log(2πM)+o(1) and F'(M)=O(1/t). On a fixed-size neighborhood of M the derivatives obtained by differentiating n log(n−x) and Stirling are
```
 F''(M) = −t²/x+O(t/x),
 F'''(M) = 2t³/x²+O(t²/x²),
 F'''' = O(t⁴/x³).
```
For example the leading third derivative comes from +2n/(n−x)^3; all other derivatives in it are smaller by at least a factor of 1/t. The fourth derivative is o(1) under the stated lower scale. Taylor therefore proves the local formula. Throughout the q band the curvature is bounded above by −c t²/x. If this tends to −∞, every integer outside floor M and ceil M loses a diverging amount to one of those neighbors, and the Gaussian curvature bound sums their contributions. The cubic term is smaller than the quadratic term by O(t/x) for bounded d, even if it diverges.

Now take x~κ L^(3/2). In the claimed wall window the Gaussian log-odds between the adjacent levels tends to u. Their cubic log-odds tends to (1/8−(−1/8))/(3κ²)=1/(12κ²). This supplies the first non-Gaussian wall shift while retaining an explicit relative proof for the actual prime packet.

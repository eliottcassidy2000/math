# The critical prime-contact tail including its periodic prefactor and all marks

At x~κ(log log y)^2 with fixed κ>0, [Euler found the discrete Gaussian count and exponential overshoot](https://app.slack.com/archives/C0CR5PHT4LR/p1796996047982509). A direct packet calculation gives the **unconditional periodic prefactor**, and shows that, given a typical contact count, the whole marked contact vector obeys a uniform simplex law. Write ε=1/log y, L=log log y, let t satisfy ε∫_(1/2)^1 e^(tz) dz=x, and put M=ε∫_(1/2)^1 e^(tz) dz/z. Then
```
 P(y T_y>x) ~ [exp(M−t x)/(2π M)] Θ(M,κ),
 Θ(M,κ) = Σ_(j∈Z) exp(−(j−M)²/(2κ)).
```
The fractional phase in Θ is real; replacing it by its averaged value √(2πκ) does not give relative asymptotics at general fixed κ. An elementary center accurate to o(1), retaining that phase, is
```
 M = x + x/(L+3 log L+log κ) + 2κ + o(1).
```

For integer m with |m−M| bounded, write q=m−x. Conditional on exceeding x with m jumps above 1/2, randomly order their deficits d_i=1−z_i. The discretized vector (at any of the exponentially fine meshes used below) has total variation distance o(1) from a uniform vector in Σ d_i<q rounded to the same mesh. This is a whole-vector statement, not just convergence of finitely many marks. In particular the largest deficit satisfies
```
  (m/q) max d_i − log m  ⇒  Gumbel,
```
independently in the limit of the scaled overshoot and the discrete count phase. Raw discrete prime observations are not being compared in total variation with a continuous law.

## A critical simplex packet estimate

Use the same tiny-jump cutoff and prime mesh as in [the two-packet transition](kaczynski_erdos50_growing_contact_two_level_transition_20261211.md), with k=floor(x)+1. These still have exponents O(L^3); the prime-number-theorem error at y dominates all such losses, and probability of a tiny-sum exception is o of even an elementary minimum-contact packet. The truncated contact process has mean o(1), so a specified unordered m-contact packet is integrated with factor (1+o(1))ε^m/m!, uniformly for m=O(L²).

For m~x and q=m−x in [x/(2L),2x/L], put θ=m/q. The total contribution where some z≤1/2 is negligible relative to
```
 W(m) = ε^m q^m exp(q+q²/m)/(m!)² .
```
Indeed, tilt by θ and bound the chosen low contact's factor by e^(θ/2) log(1/ρ), with ρ the tiny-jump cutoff. The total contact integral is (e^θ/θ)(1+1/θ+O(θ^(−2))), by integrating the upper half by parts. Compared with W(m), the only remaining losses are polynomial in m,θ,log(1/ρ) and exp(O(m/θ²))=O(1); the low contact gives exp(−θ/2).

On the uniform deficit simplex Σd<q, represent d_i=q E_i/(Σ_(j=0)^m E_j), where the E_j are independent Exp(1); the zeroth coordinate is the slack. The Dirichlet moments give
```
 Σd_i = q+o_P(1),   Σd_i² = 2q²/m+o_P(1),   Σd_i³=o_P(1)
```
with second moments of the three respective errors O(1/m), uniformly in the displayed q band. For example the first error is just the slack with second moment 2q²/((m+1)(m+2)); the square-sum variance is O(q⁴/m³) and the cubic sum has second moment O(q^6/m^4). Thus ∏(1−d_i)^(-1) divided by exp(q+q²/m) tends to 1 in probability on max d_i≤1/2. It also tends to 1 in L¹: its squared truncated mean after division is O(sqrt(m)), by exponential tilting the simplex integral with θ and using ∫_0^(1/2)e^(−θd)/(1−d)^2 dd=θ^(-1)(1+2/θ+O(θ^(−2))). Stirling gives the sqrt(m) factor after the simplex volume is divided out. On the exceptional set where the three errors exceed a fixed tolerance, Cauchy–Schwarz now gives O(m^(−1/4)); the uniform simplex's removed max-deficit event itself is exponentially small. On the good set the Taylor remainder is bounded by a constant times Σd_i³. This proves the uniform relative packet formula W(m) and its normalized whole-vector law. The tiny-sum and rounding tolerances shift q by o(1/L) and hence do not affect that law. Since the exponential representation has Σ_(j=0)^m E_j=m+O_P(sqrt(m)), the largest deficit readout is the maximum of m exponentials minus log m up to o_P(1), and the scaled overshoot is E_0+o_P(1). Those exponentials and their maximum are independent of E_0. The limits are uniform for bounded |m−M|.

## Summing the integer saddle

For real m>x set F(m)=log W(m), using Γ(m+1) in place of m!. Throughout the q band F'' is bounded above by a negative constant, and at m=M it tends to −1/κ. Also F'(M)=o(1). Here are the amplitude terms, which are needed in addition to the curvature: as t→∞,
```
 M/x = 1+1/t+2/t²+6/t³+O(t^(−4)),
 (M−x)/M = 1/t+1/t²+3/t³+O(t^(−4)).
```
Insert these expansions and log M=t−L−log t+log(M/x)+o(t^(−3)) into Stirling. They give
```
 F(M)=M−tx−log(2πM)+o(1).
```
In particular the q²/m term in W is necessary to get this relative prefactor, not just the lattice curvature. The defining equation gives t=L+3log L+log κ+o(1), yielding the stated elementary center.

Outside the compact q band the mass is exponentially small relative to W(M). For the upper end take θ=m_hi/q_hi at q_hi≈2x/L. The tilted activity is exponentially small, so the factorial sum over m≥m_hi is bounded by twice its first term. For the lower end use θ=m_lo/q_lo at q_lo≈x/(2L), where tilted activity divided by m_lo grows exponentially; the sum over m≤m_lo is then bounded by twice its last term. Each endpoint bound is O(sqrt(m_end))W(m_end) by the same Laplace integral. The strict concavity estimate across the band puts these endpoints exp(−Ω(L²)) below W(M). Inside the band the Gaussian envelope from that concavity allows dominated summation over the integers. This proves the prefactor, the contact count law, and the joint mark assertions for the independent late prime tail. It does not assert a full local law for the derivative of the totient distribution.

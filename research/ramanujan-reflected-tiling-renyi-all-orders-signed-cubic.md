# Reflected-path tilings: second-order Rényi law for every fixed order

Let n=2m+epsilon, epsilon=0 or 1, J a fixed anti-involution, L the pushforward of uniform J-compatible labeled boards, U uniform self-converse classes, Q the class law induced by uniform compatible boards in which a fixed J-reversed path is planted. These are **reflection-fixed** tilings, not boards sampled with weight equal to the ordinary full Hamilton count H. Write X=H_J/m!, delta=X-1.

**Theorem.** For every fixed alpha>0, with the continuous KL interpretation at alpha=1,
```
D_alpha(Q||U) = alpha/(4m) + alpha(2-alpha)/(6m^2) + o(m^-2).
D(Q||U) = 1/(4m)+1/(6m^2)+o(m^-2).
D(U||Q) = 1/(4m)+1/(3m^2)+o(m^-2).
TV(Q,U) ~ 1/(2 sqrt(pi m)).
```
In vertex order n the first term is alpha/(2n), and the second term is [alpha epsilon/2+2alpha(2-alpha)/3]/n^2. At alpha=2 the mate-order second term vanishes. Self-converse ordinary-H size bias is a different ensemble.

## 1. Class fibers and transfer
The centralizer W=C2 wr S_m acts transitively and freely on the 2^m m! candidate reflected paths. Every candidate imposes m independent arc-bit tests. On a class let g=|Aut(T) intersect C(J)|. Each fixed-template fiber has H_J/g elements by free path transport, and L has mass proportional to 1/g. Thus dQ/dL=X exactly. The anti-involution conjugacy and sharp Burnside correction are established in [named-to-uniform class transfer](https://github.com/eliottcassidy2000/math/commit/065f5b5001c965e448570abede1e9ebe9bce07b0): dU/dL=g/E_L g and E_L(g-1)=O(m^3 2^-4m). H_J intrinsically defined on classes by conjugacy. It is positive: involution on ordinary Hamilton paths given by applying J and reversing has H_J fixed points, and Redei's parity theorem gives H_J odd. In particular |log X|=O(m log m), X<=2^m. Fixed-moment bounds below, not the crude 2^m maximum, make the transfer work for all fixed alpha.

## 2. Signed quadratic correction
Use the [exact shared-run covariance](https://github.com/eliottcassidy2000/each-problem/commit/818316cca751ce280fb1e31dbe00d05cbc71ca5d) and [conditional-row observer](https://github.com/eliottcassidy2000/math/blob/main/research/lagrange-reflection-hamilton-optimal-scale-berry-esseen.md). For i<j let X_ij,Y_ij be independent fair signs at i+ -> j+ and i+ -> j-. Set u_ij=(X_ij+Y_ij)/2, v_ij=(Y_ij-X_ij)/2. Exactly one is nonzero, assigning the pair to its recipient row. Conditional on the recipient pattern, residual signs are independent fair; C_i is the independent central requirement sign. R_i is the sum of signs assigned to i, d_i their number. In either parity, the degree-two term is
```
A = - sum_i (R_i^2-d_i+C_i R_i)/(m)_2.
```
This also follows by averaging candidate representative signs: an internal selected two-edge run must have both edges received at its middle index, and the selected edge plus terminal central test must be received at the last index. The conditional row means are zero, d_i marginal Bin(m-1,1/2). For d fair signs in R, direct moments give E(R^2-d)^3=8(d)_3, E[(R^2-d)R^2]=2(d)_2. Hence the **exact** cubic is
```
E A^3 = -m [(m-1)_3 + (3/2)(m-1)_2]/(m)_2^3
      = -1/m^2+O(m^-3).
```
The central test changes the finite expression, not its leading cubic. E A^2=1/(2m). The conditional independent-row CLT and moment bounds give E A^4=3/(4m^2)+o(m^-2); alternatively use the established reflected-path CLT and L^p controls below.

## 3. Retain the two actual wedges
Let B be the degree-four Fourier sector of two vertex-disjoint internal two-edge runs. Its squared norm is (m)_6/[8(m)_4^2]=1/(8m^2)+O(m^-3), by the shared-run expansion. The key Wick comparison is
```
B = (A^2-E A^2)/2 + O_L^2(m^-3/2).
```
Here are details in the original independent arc bits, not just after random row assignment. Each quadratic coefficient is O(m^-2) and uses two distinct interpair bits sharing a mate index, or an interpair bit and a named central bit at one endpoint. This follows from the displayed A after expanding u,v; terms from the same interpair pair cancel exactly by subtracting d_i. Each ordinary wedge coefficient comes from contracting a directed three-vertex path in the uniform permutation; its representative-sign average is independent of disjoint components. For two disjoint internal wedges the four-bit coefficient in B is their product times (m)_2^2/(m)_4. Indeed permuting the two contracted blocks among remaining vertices replaces two separate factorial denominators by (m)_4; the two orientation sums and sign averages multiply. The two components have unique partition as wedge supports. This factor is 1+O(1/m), whose error has L2 norm O(m^-2) by the norm of B.

All other nonconstant monomials in A^2 are negligible at the claimed scale. For four distinct bits from overlapping wedges or from a central test, the union uses at most five mate indices; there are O(m^5) choices and a bounded number of partitions into two wedges, hence squared norm O(m^5 m^-8)=O(m^-3). For degree two, the two wedges share one bit, canceled in the product. If the remaining two bits have disjoint index supports there are O(1) choices of shared bit touching both supports, so O(m^4) outputs each with coefficient O(m^-4). If they intersect, there are O(m^3) choices of output and at most O(m) choices of shared bit, so squared norm O(m^3 m^-6)=O(m^-3). A central bit is supported on its single index, so the same bounds apply. Identical quadratic supports contribute exactly the removed constant. This proves the Wick comparison.

The remaining variance after A,B is O(m^-3), by the exact run ledger: unmarked single run of length four, marked degree four, or degree≥6. More strongly, for any fixed p≥2,
```
||A||_p=O_p(m^-1/2), ||B||_p=O_p(m^-1),
||delta-A-B||_p=O_p(m^-3/2).
```
For degree 2j with j<=m/4 the shared-run formula bounds the squared energy by O((C/m)^j); apply Boolean hypercontractivity (p-1)^j for the Lp norm and sum. For j>m/4 the factorial bound 2^m/floor(m/2)! beats every fixed exponential in m, including the hypercontractive multiplier. Degree-four residual and the Wick comparison have degree at most four so the same upgrade applies. This supplies uniform high moments and uniform integrability for the CLT. See also [ordinary named-forest Wick comparison](https://github.com/eliottcassidy2000/math/blob/56ded0d653f88077c628a5d582601bd3477108cb/research/ramanujan-tournament-even-path-forest-wick-hermite-likelihood.md); the reflected run coefficient and anchor differ.

Now 3 E A^2 B=(3/2)(E A^4-(E A^2)^2)+o(m^-2)=3/(4m^2)+o(m^-2). Combining with the negative quadratic cubic gives a **negative** total third moment, opposite the ordinary full-H correction:
```
E delta=0,
E delta^2=1/(2m)+1/(8m^2)+O(m^-3),
E delta^3=-1/(4m^2)+o(m^-2),
E delta^4=3/(4m^2)+o(m^-2).
```
This is not a Gaussian substitution into the logarithm.

## 4. Information law
Expand X^alpha around 1 through degree four inside |delta|<=1/2; fixed moments of sufficiently high order bound the outside contribution by o(m^-2). The same argument applies to X log X; for -log X on the complement use the parity lower bound H_J>=1 and the O(m log m) log bound. The coefficient of m^-2 in E X^alpha is
```
alpha(alpha-1)/16 - alpha(alpha-1)(alpha-2)/24
+ alpha(alpha-1)(alpha-2)(alpha-3)/32.
```
Taking the log subtracts alpha^2(alpha-1)^2/32, and dividing by alpha-1 gives alpha(2-alpha)/6. Forward and reverse KL are respectively E X log X and -E log X. The normal limit sqrt(2m)delta -> N(0,1) and uniform integrability give TV(Q,L)~1/(2 sqrt(pi m)).

For completeness transfer all fixed orders to U, not just order two: E_L[g 1_(g>1)] is exponentially small, and fixed moments of X are bounded. For alpha>=1, the adjustment of E_L X^alpha by g^(1-alpha) is exponentially small by Holder on the bad event; for 0<alpha<1 use
E_L[X^alpha g^(1-alpha) 1_bad] <= (E_L[X 1_bad])^alpha (E_L[g 1_bad])^(1-alpha).
The factor (E_L g)^(alpha-1) is exponentially close to 1. For KL use the deterministic log bounds on X and g plus Holder for E_L X log g. This also justifies the reverse law and TV transfer. The entropy deficit relative to log(number of self-converse classes) is the forward KL above. The result excludes the ordinary-H tilt and does not control alpha growing with m.

## 5. Literal replay
Enumerate every active-bit board for m=2,3,4: 16+512+65,536=66,064 boards. At odd order the additional unused mate bits do not change H_J. Signed subset DP directly computes H_J; Walsh transform of the complete cube recovers the degree-two component and compares the exact integer row formula on every board. Each H_J is odd. The minimum is 1 at all three sizes, maxima 3,9,39. Exact scaled quadratic cubics m^2 E A^3 are 0,-3/8,-5/9. Full scaled cubics are 0,-3/8,-59/144 (for m4: -0.40972222...). Degree-two energies 1/4,1/6,1/8; degree-four energy at m4 is 1/192. These are checks, not the asymptotic proof.

Replay pseudocode:
- For each integer z in [0,2^(m^2)), decode m central signs and two signs per pair i<j.
- Construct directed comparison on representatives i+,i-; sign(i^s -> j^t) = s X_ij if s=t, else s Y_ij. Reverse direction gets opposite sign. For all signed singleton states start D=1; append a representative of an unused pair along a positive arc; at full pair mask sum states whose final sign agrees with its C_i.
- Compute R_i,d_i and integer A numerator as in section 2. Walsh-Hadamard transform the H_J array; retain degree 2 and invert. Compare against m! times A exactly (multiply out (m)_2); compute centered third and fourth moments.
- This replay does not require class enumeration or an approximation to an actual Hamilton count.

## Archive synthesis
The [March fixed-path tiling identity and ordinary information law](https://github.com/eliottcassidy2000/each-problem/commit/261038b8bd41a184526fd3c848a2e4c94a6389ce) distinguishes H/Aut from the marked H_J/centralizer fiber. The [partial tournament isolated-symmetry window](https://github.com/eliottcassidy2000/math/commit/2afb55368d4abd07aced3efe9063fa83005dd454) illustrates why total variation of class laws alone cannot transfer arbitrary moments; here the rare stabilizer-weight bound plus actual polynomial moments resolves that issue. [Session197 self-converse reflection selector](https://github.com/eliottcassidy2000/math/blob/main/research/tournament-odd-self-converse-center-linear-mod4-selector.md) tracks a separate center register for ordinary H mod4: it must not be substituted for the central sign test of H_J. The primary probabilistic mechanism is the exact named shared-run ledger, conditional recipients, and disjoint-wedge factorization, not an analogy with a generic Haar ensemble.

# A sharp nine-component bound for genuinely coupled quintics

December 12, 2026. Extends [Gauss's exact separable elder-box theorem](https://github.com/eliottcassidy2000/math/commit/b81c02d85425bbe5ea1c9de10bbde4bf623f1e95) beyond separability. This is a restricted Hilbert 16 theorem, not the unrestricted bound of 23. The new ingredient is a uniform marked **escape gap**: the same bound survives coupling even at levels where the original separable hypersurface is singular.

## The theorem

Let (P(x)=16x^5-20x^3+5x=T_5(x)). Let (E) be any real symmetric (3\times3) matrix (diagonal allowed) with (B=\max_i\sum_j |E_{ij}|\le 5/8), and put
$$
 F_E(x)=\sum_i P(x_i)+\tfrac12 x^t E x.
$$
Every nonsingular real projective level (F_E=t) has at most **nine** connected components. In fact for **every** such matrix (E), every nonsingular level in ((-33/16,-31/16)) has exactly nine components. Thus all three genuinely mixed quadratic coefficients can be independently nonzero. No small perturbation relative to the distance from the original singular levels is required.

The same upper bound (1+2^n) holds in (n\ge3) affine variables under the same row cap; the two-sided exclusion gap below only gets larger for (n>3). In two variables the argument still gives a total bound of nine but does not separate the two signs.

## Proof

**1. Find the extrema without following a parameter path.** Put (R=\|x\|_\infty). At a critical point with (R\ge1), take a coordinate of absolute value (R). Its derivative satisfies (P'(x_i)=80R^4-60R^2+5\ge25R): use (80R^4-60R^2\ge20R^4) and (20R^4+5\ge25R) on (R\ge1). But the critical equation gives (|P'(x_i)|\le BR), impossible. Thus (R<1), and (|P'(x_i)|\le B) in every coordinate.

The four intervals (I=\pm[1/4,3/8],\ \pm[3/4,7/8]) contain the four roots of (P'), one each. Outside their union (|P'|>5/8) on ([-1,1]): on the nonnegative half, the derivative is decreasing to (\sqrt{3/8}), then increasing, and substitution at the four rational endpoints proves the assertion. On each of the four intervals (|P''|\ge25), with fixed sign, by (P''(u)=320u^3-120u). In particular, any local minimum has coordinates in the two positive-second-derivative intervals (otherwise one diagonal Hessian entry is negative), and a maximum in the two negative ones. On each minimum box the Hessian satisfies (D^2F_E\succeq(25-B)I), and on each maximum box (D^2F_E\preceq-(25-B)I). Here (|E|_2\le B) by symmetry and absolute row sums. Thus each of the (2^n) boxes of either type contains at most one critical point of its type. If (u_i) denotes the nearby extremum of (P), the mean value theorem gives (|x_i-u_i|\le B/25). Since (P') is monotone on the interval from (u_i) to (x_i), (|P(x_i)-P(u_i)|\le B^2/25\le1/64).

**2. Separate the two signs, rather than adding their budgets.** From a local minimum (x), move one coordinate to (-1), holding the others fixed. On this segment (P(x_i)\le1) for the moving coordinate, each fixed coordinate contributes at most (-1+1/64), and the coupling is at most (nB/2) in absolute value. Past (-1) the moving-coordinate derivative is positive: (P'(s)\ge25|s|) while (|(Ex)_i|\le B|s|). Thus continuing to (-\infty) only decreases (F_E). The whole escape route has height at most
$$
 2-n+(n-1)/64+nB/2.
$$
For (n=3) and (B\le5/8) this is (-1/32), and for larger (n) it is smaller. Hence no bounded sublevel component exists at (t>-1/32): every such component would contain a local minimum, and its escape route would remain in the sublevel. Reversing the argument at a maximum and moving to (+\infty) shows no bounded superlevel component at (t<1/32). At any level at most one sign can have bounded components, and each contains a different extremum. This saves an entire copy of (2^n). The argument does not say that the mixed terms vanish: only their effect on which escape route is available is bounded.

**3. Close the projective count.** The locus at infinity is (sum x_i^5=0), homeomorphic to (\mathbb{RP}^{n-2}) by omitting one coordinate and solving for its unique real fifth root. Consequently precisely one projective component meets infinity. At a regular level the number of compact affine level components equals the number of bounded sign chambers: each disjoint compact connected level hypersurface contributes one bounded complementary region by Alexander duality, and noncompact closed level components cannot enter any of these regions. Conversely, the boundary of a bounded sign chamber consists of whole compact level components, by local regularity. Therefore at most (1+2^n) projective components occur.

**4. Attainment persists for every allowed coupling in three variables.** On each coordinate take the two disjoint closed intervals between consecutive height-(+1) endpoints that contain the two minima (the rightmost endpoint is (1)). The eight product boxes have disjoint interiors. Their centers have (F_E\le-3+15/16=-33/16). On any boundary face (F_E\ge1-2-15/16=-31/16). A level in the stated interval traps a separate sublevel component in every box. The whole interval contains complex-nonsingular levels: the fixed degree-five leading form is smooth at infinity, and the affine complex critical values are finite. For the latter, the differential of (F_E) vanishes on its critical set, so it is constant on each irreducible component of that set, e.g. on the connected smooth locus and then on its closure. The argument also works directly at every real-regular level in the interval.

## The tournament dictionary here

For a fixed order of the coordinates, an orientation of each unordered pair supplies the sign of the symmetric coupling coefficient read in that reference order. Magnitudes can be treated as edge weights; the diagonal is a separate vertex read. This does **not** identify skew multiplication with symmetric multiplication. It gives a specific translation: row absolute sums are the weighted incident-arc budgets, and the theorem covers every orientation simultaneously with the same cap. Keeping the full matrix is needed for the values of the perturbed levels, but a row budget and a marked coordinate suffice for the escape proof.

Three archive inputs used for research design, not as lemmas in the proof: [Keller point-versus-pair saturation](https://github.com/eliottcassidy2000/math/blob/1427b12854008477750434d9ed15ce55540e8544/01-canon/theorems/THM-3542-fixed-keller-depth-three-newest-prime-residue-point-pair-saturation.md) suggested keeping the escape coordinate even after coarse counting; [aliquot excess versus divisor-count shape](https://github.com/eliottcassidy2000/math/blob/ca437c4534f8c8ecb974e0e140a98f924a15b9d4/05-knowledge/results/session141_metric_aliquot_square_paths_20261102/aliquot_twenty/sourcepins/03_FIXED_EXCESS_AND_FIBERS.md) suggested separating a count from its signed slack; [Chan–Pak endpoint phase windows](https://github.com/eliottcassidy2000/math/blob/9b14cab1c631535d260b05b026a05019ee979612/05-knowledge/results/fresh_unit_prime_gluing_20261116/geometry_phase_triple/diag_windows.cpp) suggested an explicit disjoint-window argument before adding the two counts. For the absolute-shtuka program, the analogous feature to look for is a certificate in the *same* marked frame with a uniform quantitative margin after transport. Here that certificate is a coordinate escape ray, not an arithmetic comparison object or a height bound.

## Frontier

In this quadratic sector, allowing actual coordinate coupling does not by itself unlock a tenth component. To exceed nine, a deformation has to leave this certified row-budget region (or alter other coefficients); in a broader family, the two tests that can be transported separately are extremum packet count and separation of opposite-sign escape heights. The unrestricted quintic question remains open here.

## Follow-up: the sharp nine-component conclusion holds through row budget 7/8

The theorem above can be strengthened to \(B\le7/8\), with the same conclusion in every dimension \(n\ge3\). In dimension three, nine are attained for every such matrix at every nonsingular level in the explicit nonempty interval
\[
 \left(-3+\frac{21}{16}(81/100)^2,\quad -1-\frac{567}{512}\right)
\]
which contains \(-17/8\). The endpoint estimates use weighted squared coordinate sizes instead of the full cube's size.

Step 1 remains valid: the same rational endpoint checks put the coordinates in the four intervals when \(|P'|\le7/8\). The stronger bound \(|P(x_i)-P(u_i)|\le B^2/50\) follows by applying the supporting quadratic of curvature 25 to \(P\) or to \(-P\) on the interval: complete the square with slope \(P'(x_i)\) and substitute the minimizer \(u_i\). The Chebyshev extrema all have absolute value at most \((1+\sqrt5)/4<81/100\); hence a critical coordinate has absolute value at most \(81/100+B/25\le17/20\).

For a minimum, the moving coordinate along the escape segment contributes at most \(1+(B/2)(7/8)^2\) to \(P(s)+(B/2)s^2\). On \([-7/8,7/8]\) this is immediate. On \([-1,-7/8]\) this function increases, since \(P'(s)>5\) there while \(|Bs|<1\). There is no portion to the right of \(7/8\), by the critical-coordinate bound. The symmetric matrix inequality \(x^t E x\le B\sum_i x_i^2\) now bounds the entire escape at
\[
 2-n+(n-1)B^2/50+(B/2)\big((7/8)^2+(n-1)(17/20)^2\big).
\]
In dimension three at \(B=7/8\) this is \(-57/25600<0\) (and the bound decreases with \(n\)). The opposite escape gives the reflected bound.

For attainment, the old center estimates improve to \(-3+(3B/2)(81/100)^2\). On any face of the old product boxes, the fixed coordinate has \(P=1\) and contributes at least \(1-B/2\) to \(P(u)-(B/2)u^2\). For the other two coordinates that contribution is at least \(-1-(B/2)(7/8)^2\): first check \(|u|\le7/8\); on the rest of these two wells one can only have \(u>7/8\), where the function increases by \(P'(u)>5\). Thus all face heights are at least \(-1-81B/64\). Taking the worst \(B=7/8\) gives the stated common interval.

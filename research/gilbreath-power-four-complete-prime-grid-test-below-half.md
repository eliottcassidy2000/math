# The full prime-grid test below the half-primorial cutoff

The [rational orbit dictionary](https://github.com/eliottcassidy2000/math/blob/66402954de7e8f236955d5fc813dbc93093148e4/research/gilbreath-power-four-rational-orbit-dictionary-short-arcs.md) lists all periodic centers whose arc is shorter than 1/4. Here it gives a finite test of **every** comparable-height grid below (p/n=1/2), rather than just periods one and two. [Euler's branchwise grid formula](https://github.com/eliottcassidy2000/math/blob/73f6a999628539bb2da8e218cd1f59eb7a87d4a7/research/gilbreath-power-four-periodic-atlas-prime-grid-test.md) independently gives the last-period calculation on any chosen chart. The extra fact here is that a compatible orbit cannot jump from one endpoint of the long circular gap to the other: the local tests actually exhaust the possible phases.

Fix a compact normalized prime range (t=p/n<1/2) and a corresponding upper arc bound (\delta_0<1/4), with (\delta(t)=3/4-1/(4t)\le\delta_0). We work away from equality boundaries. Put Q=4^(k−1), assume Q/n→λ∈(0,∞), and suppose sequence subsequences fix the relevant residues of p and k described below. These are local wheel feasibility tests; no common CRT upper bound is claimed.

## No endpoint switch in the large gap

Let a feasible finite orbit x have length k and fit in I of length at most δ_0. The [injectivity lemma](https://github.com/eliottcassidy2000/math/blob/aec5216ef55808e84df654d99c58f2253544056b/research/gilbreath-power-four-injective-arc-rational-centers.md) and the periodic dictionary give a period-d rational orbit y, with d bounded in terms of δ_0 and (x_0-y_0=O(1/Q)). Its points fit in the same I after an O(1/Q) enlargement, since its first d iterates shadow the first d of x. Use any fixed margin below 1/4.

For d≥2 the large gap of the periodic orbit has length (G=3\cdot4^{d-1}/(4^d-1)). Put (h_+,h_-) for the lengths available in I beyond the two ends of the periodic orbit's occupied arc. They satisfy

    h_+ + h_- < 1/4 − (1−G) = G/4^d.

For d=1 interpret G=1 and the occupied arc as the singleton, so the same bound is (h_++h_-<1/4).

Because T is orientation-preserving and injective on I, the gap of the periodic orbit containing the finite orbit point advances with the periodic rotation. In a small gap the distance to either marked endpoint multiplies by four as that gap advances (including the step into the large gap). On the step **out** of the large gap, the next gap is the smallest, of length (G/4^{d-1}). A point within h_+ of its marked endpoint maps to a point within 4h_+ of the next endpoint, strictly inside this smallest gap because (h_+<G/4^d). The same statement holds at the other end. During the next full return the distance grows by (4^d). If the point could land in the opposite endpoint extension, one would need (4^d h_+ + h_-≥G) (or the reflected inequality), impossible. For d=1 the same calculation is immediate on the single full-circle gap. Finite orbits stop whenever a required extension is missing.

Thus a point starting sufficiently close to y_0 tracks the same marked endpoint, even through repeated visits to the large gap. In the real lifts from I one has exactly

    x_j = y_(j mod d) + 4^j (x_0−y_0)

throughout a feasible word. This is stronger than merely choosing a nearby rational center after reading the whole word.

## The two explicit slope budgets for each rational center

Let (a_0=\min(0,\min_i y_i)) and (b_0=\max(0,\max_i y_i)). Put f=(k−1) mod d and (w=Q(x_0-y_0)). With δ the limiting allowed arc span, the limiting permissible interval for w is

    −B_−(δ) < w < B_+(δ),

where the inequalities may be non-strict at the limiting level, and

    B_+(δ) = min_(0≤h<d) 4^h (a_0+δ−y_(f−h mod d)),
    B_−(δ) = min_(0≤h<d) 4^h (y_(f−h mod d)−b_0+δ).

When the periodic orbit itself fits, both budgets are nonnegative. For positive w the lower wall tends to a_0 because the early positions make repeated near-unperturbed visits; the upper wall is the largest of the last occurrences of each phase, shifted by (w/4^h). Negative w is the reflected argument. Conversely if the relevant budget holds with strict slack, the positions (y_j+4^{j-(k−1)}w) all fit in a real interval through 0 of permitted length; these positions satisfy the required recurrence modulo one and hence give feasibility. If the periodic orbit does not fit, the limiting phase is impossible.

Let (u_*=y_0−1/2\pmod1=a/b) in lowest terms. For p>b, the nearest grid distance below is (ho/(bp)), where (ho=pa\bmod b), and the nearest above is ((b-\rho)/(bp)). These nearest points suffice because the budget is one-sided on each side of u_*. Thus the test at this center is

    (λ/t) ρ/b < B_−(δ(t))     or     (λ/t)(b−ρ)/b < B_+(δ(t)).

If one of these holds strictly at any center the local wheel passes; if the inequalities fail strictly at every center it fails. The common O(1/p) displacement of the finite phases is harmless away from the equalities. Only finitely many periods occur for each fixed δ_0, by the dictionary. Consequently only finitely many congruence classes of p and k occur (modulo the relevant denominators and periods), and each branch is an intersection of linear inequalities in t after multiplying by t. This completes the local phase diagram on compact subsets below 1/2, with the equalities explicitly left as finite-grid boundary tests, not misidentified as strict asymptotics.

For d=1 the budgets at (y_0=1/6) are (B_-=\delta), (B_+=\delta-1/6), giving the [mod-3 split](https://github.com/eliottcassidy2000/math/blob/cdbd79656a666cc61c4bb91c5f5be94ed79c02e8/research/gilbreath-power-four-comparable-height-prime-split.md). For d=2 the budgets are δ−1/5 and four times that number, in the order determined by the final parity; this is the [period-two mod-15 band](https://github.com/eliottcassidy2000/math/blob/bde64a08311c059756369c8c41bea058a6ef014b/research/gilbreath-power-four-period-two-and-farey-tower-obstructions.md). From d=3 on the same formula reads the full rational rotation chart rather than trying to guess one globally consistent carry sign. It does not establish a common CRT lift with a given height or actual prime runs.

## Averaging the prime classes does not require fixing tower parity

For a fixed compact p/n range below 1/2, let B be the least common multiple of the finitely many center denominators. These denominators are all odd: a periodic phase u obeys (4^d u=u\pmod1), so its denominator divides (4^d-1). Raising k by one for a branch starting at u_j has exactly the same terminal periodic label as keeping k and starting at (u_{j+1}=4u_j\pmod1). The residue calculation for the nearest grid points is also unchanged if one replaces the prime class p mod B by (4^{-1}p\pmod B). Consequently the **entire vector of passing prime regions** for k+1 is a permutation of the vector for k. Neither parity nor the larger periods need to be fixed for the *averaged* forced primorial lower exponent.

For example, define the open forbidden subset of the chosen t-range in each unit residue class by requiring both strict inequalities to fail, with margin, for every rational center. The prime number theorem in the fixed classes mod B gives as a lower exponent the mean Lebesgue length of these forbidden subsets (and one may add separately forced lower ranges). Each set is a finite union of intervals up to equality boundaries: the budget conditions become linear after multiplication by t. The permutation identity keeps the mean unchanged as k moves. This is a finite computable lower recipe for arbitrary λ, not an assertion that the listed local primes suffice for a global common center.

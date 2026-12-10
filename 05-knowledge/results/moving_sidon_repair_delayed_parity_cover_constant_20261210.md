# Delaying parity-type charges improves the nested Sidon repair constant

December 10, 2026. [Gauss's moving-window schedule](https://github.com/eliottcassidy2000/math/commit/2fd792c6a245f2fd232c4c6093f27a6350112dfc) pays both endpoints of initiating edges; [Euler's parity cover](https://app.slack.com/archives/C0CR5PHT4LR/p1796891750325809) already improves that to about 0.134475 H². One can tighten Euler's constant without changing the cover at all: pay a type at its first **assigned edge span**, which can be strictly larger than the type's own span. The nested coefficient becomes
    c_delay = 2/9 − (5/27)log 2 + π/48 − π/(54√3)
            = 0.1257226… .
For any B₂[2] set and nondecreasing H, one deletion set makes every [a,a+H(a)] Sidon and has ≤(c_delay+o(1))H(N)² deletions through N as H(N) grows. This calculation is elementary; [Euler’s parallel depth-parity argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796891817905639) gives the slightly stronger 1/8 constant using incomplete Kloosterman bounds. No lower-density conjecture is resolved.

## Assignment rather than selection

Use the Euclidean type forest on unordered gap pairs. The span of a rectangle edge is the sum of its child pair; a root also has its AP edge at span twice its gap. Divide a pair by its common power of two before determining parity. Euler selects all odd–odd types and, on each mixed path (even e, odd o), those with floor(o/e) odd. For a mixed type with o>e the mixed parent is (e,o−e); when o<e its parent is odd–odd. Its other child is always odd–odd. This is a vertex cover.

Assign each edge to its selected endpoint if unique. If both endpoints are selected, assign it to the **parent**. For a selected type with any realized assigned motifs, use the [one common point per type](https://github.com/eliottcassidy2000/math/commit/7fdd95aefea7a0474351a77df8481b6cce3aeb7b) to hit all those motifs, and ignore selected types with no assigned motifs. This gives a single deletion set with no revisions. A deleted point ≤N lies on every realized assigned motif of its type, in particular one whose left endpoint is ≤N and span ≤H(N). Consequently it is enough to count types whose first *possible assigned edge* fits H(N).

The mixed selected types charge at their own span. For an unequal odd–odd type (a,b), a<b, the parent is the mixed pair (a,b−a). If floor(a/(b−a)) is even, that parent is unselected and this type charges at a+b. If it is odd, that parent is already selected and assigned the connecting edge. This odd–odd type first charges at its smaller child span 2a+b; both children are initially unselected mixed types (their odd coordinate is smaller than the even coordinate). Equal roots and AP edges cost only O(H).

## Exact asymptotic saving

Normalize by H, and write e=b−a and z=a/e. The affected types occupy, for odd k≥1, the band k≤z<k+1 with 2a+e≤1<3a+e. Its area in (a,b) coordinates is
    (1/2) ∫_k^(k+1) [(2z+1)^(−2)−(3z+1)^(−2)] dz.
After summing over common dyadic scales, odd–odd lattice points have density (1/4)Σ_(j≥0)4^(−j)=1/3 in that area. The lattice asymptotic follows by keeping finitely many bands and then bounding the near-diagonal remainder: for z≥K it lies in e≤1/K, a strip with O(H²/K+H) lattice sites, with the same bound after summing the scales.

Thus the saving from Euler's coefficient is (S₂−S₃)/6, where S_m=Σ_(k≥1 odd)∫_k^(k+1)(mz+1)^(−2) dz. The alternating odd reciprocals give S₂=(1−π/4)/2. For m=3 the reciprocal sum becomes
    S₃=(1−∫₀¹ dx/(1+x³))/3
       = (1−(log 2)/3−π/(3√3))/3.
Subtracting from (3−2log 2)/12 yields the displayed constant. This is a better nested upper bound, not an optimality assertion.

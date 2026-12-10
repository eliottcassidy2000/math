# Saturated outer layers: full cycle counts and a gap-dependent Gaussian law

This extends [Gauss's odd-gap and coincident-gap Hamilton census](gauss_three_layer_saturated_outer_census_20261210.md) and [Euler's even-gap census](https://app.slack.com/archives/C0CR5PHT4LR/p1796940282080309). The geometry is the three-layer cycle model, not the unrestricted Lovász conjecture.

On q=2h+1 odd sites, let A and B be maximum outer matchings with gaps q−1 and d−1, respectively, and choose a middle matching M. Here all products are R A M B with R the +1 rotation. For 2≤d≤q−1 even put
    I={d+1,d+3,…,q−4},     J={d−2,d−1,q−2,q−1}.
Use an empty I if the interval is empty, and take J as a set. A middle start is in I if its edge belongs to the active path; J lists its possible bridges. Write b=|M∩J|, s=|M\(I∪J)|, and o for the number of odd runs of selected sites in the ordered path I. Then the **full cycle count** is
    C=3−b+s+o.
It applies also to q=3,d=2. For q≥5 it gives C=1 only if two compatible singleton bridges are used, no short edge is selected, and active runs all have even length. For internal even d this is Euler's formula: at middle size 2k the count is (3 at d=2, otherwise 4) binom(|I|−k+1,k−1). At d=q−1 only one middle works (two bridges). The new cycle formula also counts every non-Hamilton outcome.

## Peel the singleton cycles without moving the remaining chords

Conjugate the product by B to obtain (B R A) M. The cycles of the base B R A are the fixed sites d−1,q−1, and the cycle in order
    0,1,…,d−2, d+1,d, d+3,d+2, …, q−2,q−3,
where the tail is omitted when d=q−1. This follows directly from the two gap matchings; at q=3 the long cycle is simply the remaining singleton.

Every middle edge touching a fixed site belongs to J. Because M is a matching, the selected J-edges either insert one or both fixed sites into the long cycle, or use the shared edge and merge the two fixed sites without touching the long cycle. They commute with all other middle swaps and each decreases the base cycle count by one. Inserting a site preserves the cyclic order of the remaining endpoints. Every possible remaining chord is short (adjacent in that order), except the length-three chords whose starts are in I. Their interlacement graph is the path of consecutive starts in I: each crosses its two neighbors when present and no other. Short chords are isolated. The [Cohn–Lempel equality](https://www.sciencedirect.com/science/article/pii/0097316572900106) gives the residual increase as the nullity of the induced binary adjacency. Each short chord contributes one; a path component contributes one iff its length is odd, by elementary elimination on a path. This proves the formula. It is also a bounded-state exact polynomial (mark bridges by y^−1, short starts by y, and close each odd active run with a y, using an overall y³). Track previous physical occupancy for matching legality and one run-parity bit on I.

## The macroscopic gap mark is uniform and survives in cycle density

Now choose both outer matchings uniformly and independently on odd q, and choose M uniformly among all cycle matchings. Conditional on their directed gap d, let m be the number of active path starts. For odd d=2j+1, [Gauss's path description](gauss_three_layer_saturated_outer_census_20261210.md) gives m=j+1; for even nonzero d use m=|I|=max(0,h−d/2−1). At coincident gaps use any m differing by O(1) from h, a case of probability 1/q. Define α_q=2m/q. Then α_q converges to U uniform on [0,1]: the odd d's use d/q up to O(1/q), and the even d's use 1−d/q up to O(1/q). Each parity subsequence is uniform across the interval.

Put p=(1−1/√5)/2. In probability conditional on d, uniformly on compact subintervals of 0<α_q<1,
    C/q − (p−p² α_q) → 0.
In particular the unconditional cycle density has a genuine uniform limit on [1/5,p], not a single concentration point. Both gap parities drive the same local law but reverse which end of the interval they traverse.

## Conditional fluctuations from two positive transfers

This also has a joint two-scale limit. Define
    μ(q,m)=p(q−2m)+(2/5)m,
    V(α)=(1−α)·0.0894427191… + α·0.1252198067….
Then
    (α_q, (C−μ(q,m))/√q) ⇒ (U, √V(U) Z),
where Z is standard normal independent of U. The conditional form holds for deterministic gap sequences with α_q→α∈(0,1).

Here are the transfers and exact derivative specifications. Away from O(1) boundary locations, the normal segment counts one cycle for each occupied physical start. The matrix on the previous occupancy bit is S(y)=[[1,y],[1,0]]. Its Perron root λ_s(y) satisfies λ²=λ+y. Inside the active segment, alternate an active site with an ordinary physical site. Retain the active state 0, odd run, or even run. One block consists of an intermediate ordinary site and the next active site. Ordinary occupancy contributes y, and an odd active run contributes y when it closes. The transfer is
    U(y)=[[1+y,1,0],[y,0,1],[1,1,0]].
Thus the Perron root λ_a(y) is the root near (3+√5)/2 of
    λ³−(1+y)λ²−(1+y)λ+y=0.
The first and second derivatives in t of log λ_s(e^t) at 0 are p and 1/(5√5). Those of log λ_a(e^t) are 2/5 and 0.2504396135…, respectively; the derivative formula defines the latter exactly. This gives V above. Since p−p²=1/5, the conditional means can equally be written q(p−p² α_q).

For completeness, opening the active interval and keeping track of the two interface occupancies writes the generating function as a contraction of S(y)^(q−2m+O(1)) and U(y)^(m+O(1)) with fixed finite boundary maps. The first active state is determined by its occupied bit, and the final odd run is closed at the boundary; the cyclic compatibility is simply no adjacent occupied physical sites. Changing these boundary conventions or treating the finitely many bridge starts as normal alters C by O(1) uniformly, and the number of initial/final interface patterns is fixed. The generating function of this adjusted statistic has an analytic nonzero leading prefactor at y=1: both transfers there are primitive and compatible boundary patterns with positive weight exist (all zeros at the interfaces suffices). Perron projection in a neighborhood of y=1 therefore gives the normalized moment generating function as a product of the two leading eigenvalue powers times a factor tending to one at y=e^(t/√q), with exponentially small remainders if both segments are linear. Taylor expansion gives the conditional Gaussian limit, unchanged by the bounded error. This is uniform for α_q in compact subsets of (0,1); the fraction of gap marks outside such sets can then be taken arbitrarily small. That proves the joint limit.

## Exact controls

The cycle formula and all Hamilton coefficients match literal composition for 371,555 middle masks across 55 even-gap boards of odd order 3 through 21. At q=13,d=6, the cycle histogram from one through eight cycles is (8,48,113,145,119,64,21,3); the eight Hamilton middles split evenly between budgets two and four.

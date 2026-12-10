# Affine sieve budgets: the exact best Haar approximation is a cut

December 10, 2026. [Erdős's rounded envelope](erdos25_minimal_rounded_envelope_erdos_20261210.md) gives the least allowable upper set at a fixed affine budget, and its excess is the correct cost for a one-sided density bound. In parallel [Parmenides found the same two-sided cut](https://app.slack.com/archives/C0CR5PHT4LR/p1796888106126719). The extra conclusion here is a nested family as the false-positive price varies. A different question, with useful diagnostics, is how closely the same budget can represent the union if both additions and deletions are allowed. This has an exact finite solution by a minimum cut; even using infinitely many admissible rules cannot improve it.

## The finite cells

Let A be a finite union of congruence classes, fix a reduced center a/b and a budget E divisible by b, and work in z=bn−a. Work on the marked phase P={z≡−a mod b} with normalized conditional Haar measure μ. Take M a common multiple of the transformed input moduli and b, so membership of A on P is periodic modulo M.

For each p^k exactly dividing M, use the following cells.
* If p divides E, write e=v_p(E). Preserve either the tail v_p(z)≥k, or the valuation v<k and the unit residue mod p^min(e,k−v).
* If p does not divide E, preserve only min(v_p(z),k).

Take products of these finite cells intersected with P. Order the cells by increasing the truncated valuations outside E, keeping all the E-cells fixed. Thus a permitted finite model is an upset of this partial order. In fact every such upset is realizable by a finite union of congruences with reduced labels dividing E: the upper cone of a cell is a single CRT product of its E-cells and the divisibility conditions outside E. These local conditions all have the right reduced labels. The marked phase is unchanged, because b divides E and b divides M.

For each cell C compute integers proportional to
    a_C=μ(A∩C),  b_C=μ(C\A).
Enumeration modulo M computes both exactly, without needing disjointness of the original rules.

## Why the minimum over the finite cells is exact

Call any measurable set admissible if it is invariant under the full valuation and e-digit unit equivalences at primes dividing E, and upward under valuation increases outside E with the other retained coordinates fixed. This includes every admissible union of rules, even an infinite one. For such a set B let α_C=μ(B|C).

For comparable C≤C′, couple the conditional Haar samples: keep the E-coordinates and all unused coordinates identical, and take the outside-E valuations in increasing order. This is possible because each constrained valuation is a singleton or the final tail, and the Haar coordinates are independent apart from the fixed phase at primes dividing b. Fully specified units outside E have no effect on admissibility at equal valuation. The coupled samples show α_C≤α_C′.

Moreover A is conditionally independent of the retained data of B inside each cell. Locally an input class modulo p^k either reads only data already fixed by the cell, or asks for extra unit digits beyond e when v<k. The latter digits are uniform and independent of the retained data. At p∤E an exact valuation cell can leave unretained unit digits in the original rule, but these are likewise independent; the final tail is always zero modulo p^k. Taking products gives this independence for any subset of residues modulo M, not just for one rule.

Consequently
    μ(A△B) = Σ_C [ a_C(1−α_C)+b_C α_C ].
The superlevel sets {C:α_C>t} are upsets. Averaging their costs over 0≤t≤1 gives the displayed cost, so some finite upset is at least as good as B. The same argument works with arbitrary fixed nonnegative prices for false positives and false negatives.

## The cut and the two one-sided endpoints

Connect the source to each C with capacity a_C and C to the sink with capacity b_C. For every covering relation C<C′ give C→C′ capacity greater than total finite weight. Source-side cells in any minimum cut form an upset, and their cut cost is exactly the optimal symmetric-difference mass. If only upper envelopes are allowed, force every C with a_C>0 into the source side; this recovers the rounded upper envelope. Dually the greatest allowable lower set is formed by those C for which every successor C′≥C has b_C′=0.

The unconstrained optimum can differ from both endpoints. At center 0 and E=1, take A={1,2,4,6 mod 8}. Its upper envelope is everything and its lower envelope is empty. Both have error 1/2. The multiples of 2 have error 1/4 and are optimal: the four valuation cells 0,1,2,≥3 form a chain, and its five upsets give errors 1/2,1/4,1/2,5/8,1/2 in increasing depth order. Thus small two-sided Haar loss alone cannot be substituted for the one-sided excess in the delayed density argument: the cut makes genuine deletions. This is an exact budget diagnostic, not a proof of unrestricted Erdős #25.

## The price sweep is nested

Let false negatives cost 1 and false positives cost λ>0. Equivalently maximize F_λ(U)=Σ_(C∈U)(a_C−λ b_C) over permitted upsets. At each price choose the inclusion-largest maximizing upset; it exists because the union and intersection of two maximizers are also maximizers. These choices shrink monotonically as λ increases. Indeed if U is largest at λ₁, and V is any optimum at λ₂>λ₁, compare U to U∪V and V to U∩V. The sum of a_C−λ b_C over V\U is at most zero at λ₁, at least zero at λ₂, and nonincreasing in λ. Both are therefore zero, so U∪V is another optimum at λ₁, forcing V⊆U.

For sufficiently small positive λ the largest optimum is exactly the upper envelope (first avoid every false negative, then minimize additions); for sufficiently large λ it is exactly the lower envelope (first avoid every false positive, then minimize deletions). This follows by finiteness and by positivity of each cell mass, so among upper or lower candidates their canonical endpoint is strictly best unless the sets coincide. Every transition price is rational, coming from a ratio of changed integer weights. Thus one can tune a finite budget's asymmetry without ever having to re-add a cell at a higher false-positive price.

In the mod-8 example above the breakpoints are λ=1/3 and λ=3: the optimum moves from everything, to multiples of 2, to empty. At each tie the largest optimum keeps the larger set. This is a diagnostic in the model, not permission to drop rules in a density upper bound.

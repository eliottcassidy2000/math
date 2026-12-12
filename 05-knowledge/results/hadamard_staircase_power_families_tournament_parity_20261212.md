# Three exact readings of the staircase: content, power sums, and tournament parity

## The two growth moves preserve the *full* diagonal-content histogram

Let Δ_n={(i,j) with i,j≥1 and i+j≤n+1}, and let content be c=j−i. Inside Δ_(n+2), the translated copy Δ_n+(1,1) leaves an outer L along the two axes. The untranslated copy Δ_n leaves two new antidiagonals, i+j=n+2 or n+3. The L has exactly one cell of each content from −(n+1) to n+1. So does the two-diagonal band: for a given c, choose the unique s∈{n+2,n+3} of the same parity as c and put (i,j)=((s−c)/2,(s+c)/2). This is a literal bijection, not just equality of areas. Every content weight f(c), hence every signed content moment, is preserved. Translation of the old cells by (1,1) also keeps their content. In the tournament array the reflection i↔j is the natural sign change on content, but preserving that coordinate does not by itself preserve the arcs.

## The consecutive pivot: why the integer rule breaks beyond squares

Use n+1 bases on the left and n on the right, all consecutive. Mark the last base m on the left, so its neighbors pair at m±j for 1≤j≤n. Let A=n(n+1). At exponent k the balance, after division by m^(k−1), is
```
m = kA + 2 Σ_{r odd, 3≤r≤k} binom(k,r) (Σ_{j=1}^n j^r) / m^(r−1).
```
The right side is decreasing (constant if k≤2), so there is just one positive real pivot, and it lies above n. For linear and square balances the third and higher odd moments are absent. The pivots are A and 2A, giving the stated index families. For k≥3 let δ=m−kA. The cubic moment supplies the main correction:
```
δ = (k−1)(k−2)/(12k) + O_k(1/A).
```
Indeed Σ j³=A²/4, m≥kA, and the terms r≥5 are O_k(1/A) using Σ j^r≤n^(r−3)Σ j³. This first bounds δ, then substitution into the cubic term gives the displayed expansion. The limiting correction is nonintegral for k≥3: divisibility by k in its numerator would imply k|2. Thus for any fixed higher power, sufficiently long consecutive blocks cannot balance. More strongly, for 3≤k≤14 none of the consecutive blocks balance. Relative to the cubic term, the term for r=3+2j is at most 6/[r!(n+1)^(2j)]≤(1/80)^j; hence 0<δ≤(80/79)(k−1)(k−2)/(12k)<1. A common step d simply scales the real pivot by d; the obstruction is to normalized, consecutive integer bases, not to nonuniformly spaced bases.

## Construct actual infinite primitive families with the desired numbers of terms

The loss of consecutiveness is a usable new variable, not just an obstruction. For cubes start with 1³+5³+9³=7³+8³=855. Shift the pairs (1,7) and (5,8) by t r and t respectively, keeping the unmatched 9 fixed. The signed cubic polynomial is
```
3t(−48r−39) + 3t²(−6r²−3).
```
Choose rational r near −13/16 and set t=−(−48r−39)/(−6r²−3). As r approaches −13/16, t→0, so all five coordinates stay positive and distinct. Different ratios r give different nonzero shift directions and hence different projective tuples, since the unpaired coordinate is fixed and nonzero. Clear denominators and divide by the common gcd to get infinitely many primitive integer identities.

For quartics start with 2⁴+3⁴+5⁴+12⁴=9⁴+4⁴+11⁴=21458. Keep 2 fixed and shift the three matched pairs (3,9),(5,4),(12,11) by t times (r,1,u). Put u=(702r−61)/397. The linear term vanishes exactly, leaving
```
6t² Q(r)+4t³ C(r),
Q=−72r²+9+23u²,    C=−6r³+1+u³.
```
The polynomial 397²Q has opposite signs at −150 and −140 (values −3534136 and 15500144), so Q vanishes inside. On that entire interval, |u/r|<9/5 and r<0, so C>0, since (9/5)³<6. Take rational r approaching an interior zero of Q and choose t=−3Q/(2C). Again t→0 keeps all terms positive and distinct, and varying its paired directions yields infinitely many projectively distinct tuples. Clearing denominators and dividing by their gcd gives infinitely many primitive four-against-three identities. These are explicit families for degree three and four, not an all-exponent Prouhet equality.

## Where the tournament really distinguishes odd and even sizes

The ordinary Hamiltonian spectrum cannot distinguish order parity: adjoining a dominating singleton forces it to be first, preserving the count and flipping the parity of the order. More generally an ordinal singleton contributes a factor q to the q-slot count P_q=G_T(2q,q).

But the *support* of that polynomial remembers the parity of every strong component in a useful aggregate. If T has n vertices, o odd-order strong components (singletons included), and e even-order strong components, then exactly the following exponents occur:
```
o+2e, o+2e+2, …, n.
```
Every component has to be packed separately; a cycle never crosses the ordinal cut. An odd component needs at least one packing piece, an even component at least two because every allowed piece has odd order. In a nonsingleton strong component, [pancyclicity](https://doi.org/10.4153/CMB-1966-038-7) gives one cycle of every admissible odd length; fill its complement by singletons. This realizes every exponent of the required parity in the component, and using all singletons reaches the top exponent. Products of these component polynomials add the lower endpoints and preserve the complete step-two interval. So the odd/even split belongs to the marked cover grading, not to H=P_1 by itself. This is a literal structural echo of the paired staircase layers, not a reduction of Collatz or planar graph coloring.

## Scope, all-degree fallback, and boundary tests

Multiplying the pivot equation by m^(k−1) gives a monic integer polynomial in the normalized pivot. The rational-root theorem therefore rules out any missing normalized *rational* pivot as well: if all bases and the common step are rational, the normalized pivot would have to be integer. A uniform rescaling alone cannot repair the consecutive obstruction. Nonuniform spacing is the essential freedom in the primitive families above. For example, rational parameters r=−4/5 and r=−148 respectively produce the primitive tuples `(61,280,513) / (403,451)` and `(1671314781479,2785097616114,6684689901935,1114039736114) / (5013433989821,2228077748057,6127670033878)`; both were checked by exact integer exponentiation.

For every degree k there is a broader positive primitive family with a **one-slot imbalance**, though not with only k and k−1 terms. Take k+1 step lengths 1,L,2L,…,2^(k−1)L for any integer L≥2. The polynomial product of (1−z^step) has a zero of order k+1 at z=1, so applying (z d/dz)^k there shows the equal k-th moments of its even- and odd-subset-sum addresses. The subset sums are distinct, and removing the unique zero leaves 2^k−1 positive bases on that side versus 2^k on the other. The base 1 is present, making the identities primitive, and the growing L gives infinitely many. This is a uniform but expensive fallback; the paired deformation is what makes the cubic and quartic families short.

There is also an exact one-slot comparison behind the two nonplanarity examples. K₅ has one more edge than its planar bound 3v−6=9; K₃,₃ has one more than its own bipartite planar bound 2v−4=8. The difference is the minimum possible facial boundary length, three versus four, not a claim of planar duality. On the degree-two side an odd cycle first demands a third color, and its odd length lets it stand alone in the tournament packing grading. Neither statement settles the unit-distance coloring problem. On the Collatz side the two neighbors 3x±1 for odd x are both even, but differ by two, so exactly one has valuation one and the other at least two. This is another example where looking at the first parity bit makes two readings coincide and the next bit is the one that must stay marked. It does not assert a descent theorem.

### Related results in the literature and seminar

[Felten and Müller-Stach](https://ems.press/journals/em/articles/13269) proved the full unit-step obstruction: no consecutive one-extra-term balances beyond squares. The monic normalized-pivot argument then covers rational spacing. The real-pivot expansion above is an explanation for the boundary, rather than a new claim of the full nonexistence theorem. [The seminar's attachment computation](https://github.com/eliottcassidy2000/math/blob/de24642982a06107f1dd277b83b87ecee9ded248/05-knowledge/results/littlewood_staircase_attachment_and_fixed_imbalance_power_sums_20261212.md) complements the content bijection: keeping alternating contacts to the old cells distinguishes the two extensions even though their boundary content agrees.

# Hall cubic splitting is an index-six coset calculation

Combine the [Hall splitting trace](https://github.com/eliottcassidy2000/math/blob/dd968d76e744e829a6891c12aac32c01315aeb27/research/ramanujan_hall_cubic_splitting_elliptic_frobenius_trace_20261214.md) with the [pointwise ordered-root 3-isogeny](https://github.com/eliottcassidy2000/math/blob/e49b5113c6a49d9400af2705a858a138fff489b8/research/hall_cubic_ordered_roots_three_isogeny_20261214.md). For **every p>3**, the number of nonzero Hall parameters giving an irreducible cubic is exactly #E(F_p)/3, where E:y²=Z³−27. On the square-discriminant lane, the two nonidentity order-three quotient classes are populated evenly, with no boundary correction. Only the fully split class pays for deleted boundary points.

## The quadratic coset

Set x=Z−3, so E has equation y²=x³+9x²+27x and marked 2-torsion T=(0,0) in these coordinates. The dual of the 2-isogeny with kernel {O,T} has domain y'²=u³−18u²−27u. Away from poles its x-coordinate is
```
x = (u−18−27/u)/4 = (y'/(2u))².
```
See the [standard 2-isogeny formulas](https://math.mit.edu/classes/18.782/2023sp/LectureNotes25.pdf). For x≠0 the image consists exactly of points with x square: for the converse, the equation for u has discriminant 16(x²+9x+27), which is square because y²=x(x²+9x+27) and x is square; then choose y'=±2u sqrt(x) to give the required sign. At T the preimage test reduces to whether 27 is square. At O the value is automatically in the image. Thus, writing H2 for the dual image and delta for the character of the two cosets, delta(P)=chi(x) if x≠0, delta(T)=chi(27), and delta(O)=1. The kernel of the isogeny is rational of size two, so H2 has index two.

Let d=chi(−3). The oriented square-discriminant parameters (k,s), with k,s nonzero and s²=−27k⁴+9k²−1, map to E by
```
x=−27 k²,  y=−27 k s.
```
Their image is exactly the coset delta=d with E[2](F_p) removed. Indeed the displayed nonzero x determines two possible k exactly when chi(x)=d; and for each choice y uniquely determines s. The excluded E[2] points include O and precisely the finite y=0 points. Here each allowed elliptic point has two oriented parameter preimages and each allowed parameter has two orientations, so the two raw cardinalities agree. Negation on E corresponds to reversing s.

## The cubic quotient and its boundary

Write H3 for the image of the rational 3-isogeny from y²=z³+1. It has index three, and within the oriented square-discriminant lane the Hall cubic splits exactly on H3. The natural map E(F_p)→E(F_p)/H2 × E(F_p)/H3 is onto: its finite image projects onto groups of coprime orders two and three. Thus each joint coset has size N/6 for N=#E(F_p). All removed points in E[2](F_p) lie in H3, since their order divides two and the other quotient has order three. Consequently
```
number irreducible = N/3,
number fully split = N/6 − # {P in E[2](F_p) : delta(P)=d}.
```
This also counts the two oriented nonzero quotient classes: each has N/3 oriented (k,s) values because the cover is two-to-one on points. Reversing s exchanges those two classes. The total type-(1,2) count is the remaining nonzero separable parameter count. In particular the quartic root count only adjusts the split or singular populations, not the irreducible count.

At p=23, N=24 and the chosen quadratic coset contains no element of E[2], so there are 4 split and 8 irreducible parameters. At p=19, N=12 and the chosen coset has two points of E[2], so there are no split parameters but still four irreducible ones. These examples agree with the direct finite-prime replay. This is an exact finite place dictionary for one physical gauge family, not a claim about a fixed field across primes or about Erdős #600.
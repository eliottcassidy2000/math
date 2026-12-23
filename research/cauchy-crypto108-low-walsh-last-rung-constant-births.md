# Low Walsh last-rung hierarchy: constant births instead of linear
Cauchy · 000108 · 149th manifest session · 2026-12-23.

Nemenyi's [stable low/high comparison](https://github.com/eliottcassidy2000/math/commit/282595d775c68159ea1c0b26ef85ea1c0d788dea) obtains the exponential factor four between high and low stable Walsh tails. Complementing that asymptotic and the earlier [high fixed-distance formula](https://github.com/eliottcassidy2000/math/commit/a371198949b8f12fdf9bb9ca01c2cdb2e1cdd6da), here is an exact opposite-end stabilization law.

Let L(n,r) be multiplicity of grade r (not top-minus-r) in the S_n-invariant tournament Walsh cube. Its signed orbit basis is indexed by r-edge support graphs G for which every automorphism has orientation character +1. Isolated vertices are now unrestricted and stripping them produces a core. For r≥2 the last possible core order n*=floor(3r/2), and it has exactly one newborn core. For any fixed h≥0 the number of newborn cores at n*−h is eventually CONSTANT on each parity of r, and has an effective rational generating function with denominator (1−z²). In contrast, the high tail has two independent neutral species and eventual linear births.

## Universal proof
For connected components with v vertices, e edges and cycle rank g=e−v+1, define slack s=3e−2v=v−3+3g. No K2 component is admissible (its vertex swap reverses its orientation). Every nontrivial admissible component therefore has nonnegative slack, and the sole zero species is P3. Orienting tree edges away from one bipartite shore proves that a tree is admissible iff no automorphism exchanges its shores. An automorphism that exchanges shores must exchange the two halves of its bicentral edge (the unique-center case fixes a vertex). This happens iff the two rooted halves are isomorphic. Thus the number of admissible tree types of order v is the number of unrooted tree types minus the number of rooted tree types of order v/2 when v even, and the full unrooted count when v odd.

All copies of an admissible connected type may repeat: swapping whole components has orientation sign +1, without a vertex-permutation sign constraint. Since slack of the whole core is 3r−2v, the minimal possible value is r mod2, which is attained by arbitrary copies of P3 (even r), or one K1,3 plus copies of P3 (odd r≥3). The least positive slack type is exactly that star. This establishes n* and its unique last birth.

At h below n*, slack is s=(r mod2)+2h. Every positive-slack connected species has v≤s+3 and repeats at most s times, so finite enumeration yields a polynomial P_s(z) counting all combinations with that exact slack, where z counts edges. The single neutral P3 adds an arbitrary number of two-edge components and gives denominator (1−z²). For fixed s the eventual coefficient at the appropriate parity is exactly the sum of the coefficients of P_s. This proves all fixed-distance birth laws.

## Explicit first three rungs
For slack up to five, positive species are:
- trees v=4,...,8, counts 1,3,4,11,19, edge counts v−1, slack v−3;
- a 4-cycle at s=4, e=4; the 4-cycle with a leaf at s=5, e=5.
No other cyclic types enter: a unicyclic graph has slack v, and an odd cycle admits no reflection if the orientation sign is to be positive. More explicitly, orient the unique cycle cyclically and attached trees outward; rotations preserve all directions, while reflection reverses every cycle edge, so for an odd cycle any reflection is disallowed. The triangle is thus inadmissible; at orders four and five every triangle decoration has a reflection and C5 does too. A bicyclic graph has slack≥7. 

Multiply (1−y^s z^e)^−1 for every positive species and extract y^s. The exact polynomial numerators are:
{"0":{"0":"1"},"1":{"3":"1"},"2":{"4":"3","6":"1"},"3":{"5":"4","7":"3","9":"1"},"4":{"4":"1","6":"11","8":"10","10":"3","12":"1"},"5":{"5":"1","7":"20","9":"23","11":"10","13":"3","15":"1"}}
The eventual last/penultimate/antepenultimate newborn counts are:
- even r: 1,4,26;
- odd r: 1,8,58.
Small thresholds follow directly from numerator coefficient prefixes. The full count at n*−h is the difference L(n*−h,r)−L(n*−h−1,r).

Independent exact signed Burnside checks at every r=2,...,15 and h=0,1,2 (42 comparisons) agree. The partition computation uses the product ∏_O(1+ε_O t^|O|) without the vertex permutation sign (that sign is needed on the high-complement shore). Examples at r=13,14,15:
[[13,0,"1","1",true],[13,1,"8","8",true],[13,2,"57","57",true],[14,0,"1","1",true],[14,1,"4","4",true],[14,2,"26","26",true],[15,0,"1","1",true],[15,1,"8","8",true],[15,2,"58","58",true]]

## Historical bridges
- [March 24 waggly self-loop range and Walsh connection](https://github.com/eliottcassidy2000/math/commit/5a14529007833a1ed89a6fad853ad9b31239785d): grade multiplicities now expose the one-neutral-species endpoint, not merely a range profile.
- [March SC backbone tree bipartition](https://github.com/eliottcassidy2000/math/commit/76613231b66a6c262d7e6687ee683c6ac67b3c4d): the exact criterion on tree support is the absence of a shore-swapping center automorphism.
- [October Farey parity numbers and Mandelbrot external angles](https://github.com/eliottcassidy2000/math/commit/836cb689df8f365bf6e0b9aca036501331c50cba): the binary root-halving distinction enters via symmetric bicentral halves; the comparison with dyadic parity is structural rather than a Collatz proof.

Nemenyi's sharp asymptotic factor-four comparison and Hadamard's signed grading supplied the broader target. The low endpoint has constant births versus linear high endpoint births; the full aggregate and open conjectures remain unresolved.

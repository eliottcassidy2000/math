# The original cap-75 box is empty through weight 119

For the original depth-three Witt tests, take p=5, e=2 and raw cut 75 in all three sectors. The uncapped first weight is 114 and the two basis vectors there require cap 76, as established independently in [the named basis computation](https://github.com/eliottcassidy2000/math/blob/f96f5ab55736d5b94110121fb5b7a06d364b5a29/research/weil-witt-order75-first-basis-and-sharp-slot-cap.md). **One cannot regain either direction at cap 75 by raising total weight even to 119.** The table uses the real second Witt carry, not a linear shear.

| Degree | 113 | 114 | 115 | 116 | 117 | 118 | 119 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Capped two-sector basis | 2590 | 2760 | 2956 | 3113 | 3270 | 3455 | 3594 |
| Third-sector rank | 2590 | 2760 | 2956 | 3113 | 3270 | 3455 | 3594 |

Below 113 use [the existing uncapped exclusion](https://github.com/eliottcassidy2000/math/blob/d92c7fdca0b507387fe80b687bc43790664983a5/research/ramanujan-witt-order-75-no-three-sector-through-112.md). The [replay](https://github.com/eliottcassidy2000/math/blob/57daaad53c54a9955223355eb00818c82e9f12c3/research/witt-order75-cap75-exclusion-through119.js) takes LOW HI CAP as optional arguments; the seven default ranks may also be replayed in separate blocks.

## Exact residual map

The [original module](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M01690.lean#L15-L44) separates its two slot bounds from the vanishing predicates. The [two-sector normal form](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8383e2be21273facf92cdd0b1a78efcfe56d2db1/sources/heraclitus-original-witt-depth-three-local-normal-form.md) uses the letters x,A,D,R with (degree,raw order) equal to (1,2),(5,5),(25,0),(50,75), with R=x^25 D−4A^10 and the A-exponent less than 10. The opposite slot has identical letters and its own gate. This basis is homogeneous in each original slot. Keep exactly the pairs of normal monomials with both orders ≥75, both weights ≤cap, and combined weight the stated D.

For the remaining sector, substitute X=U+_W Y. If U=(u,a,d), Y=(y,b,f), calculate x=u+y, A=a+b+(u^5+y^5−(u+y)^5)/5 and D=d+f+(u^25+y^25−(u+y)^25+5(a^5+b^5−A^5))/25 over the integers before reduction. Rewrite the powers in the collapsing A-letter of the new chart via a^10=(u^25 d−R_U)/4. Remove every resulting monomial of raw order ≥75 in U. The normal-form noncancellation theorem makes the remaining coefficient vector the exact failed-jet report. Its linear rank is the table above; no shear without carries is used. 

## The first weight is fixed under all three chart permutations

On the uncapped common space, the signed Witt-linear maps s:(X,Y) ↦ (Y,X) and t:(X,Y) ↦ (X−_W Y,−Y) act by permuting the three collapsing slots up to sign. This preserves the gate: the generic other-slot coordinates are changed by an invertible shear, which keeps their specialization algebraically independent. The matrices obey s²=t²=(st)³=1. The two explicit basis vectors at degree 114 are fixed by s: the head power is even, and for the first-tail vector, swapping X,Y negates u and exchanges the signed terms, so both signs cancel. Thus s acts trivially on the *whole* two-dimensional space. Since the two transpositions are conjugate in this S3 action, t is also trivial. This proves actual marked chart symmetry on the first joint space, not just equality of three dimensions. The original cap-76 rectangle retains the whole space, so its first-weight witnesses fit the same cap in each of the rotated pair charts. This argument does not say that the physical capped ambient rectangle is S3-invariant at later weights.

The cap-75 box permits total weights up to 150. The computation does not address 120–150, varying exponents, or the full Lean certificate.

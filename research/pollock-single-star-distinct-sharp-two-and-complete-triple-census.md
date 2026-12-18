# Distinct single-star tetrahedral runs stop at two

The [seven-slot single-star result](https://github.com/eliottcassidy2000/math/blob/9f9bfee94b209e95fae6aae03f09c787eeba70c9/research/heraclitus-pollock-single-star-exact-three-consecutive-cutoff.md) showed that three consecutive fixed-moment totals are possible with repeats, and left the distinct case open. With pairwise distinct indices the exact maximum is **two**, allowing both integer and half-integer pair centers. There are exactly **three** three-consecutive moment-and-center patterns when repeats are allowed, up to common translation.

## Convert small output differences into small physical displacements

A star has three reflected pairs with twice-center p (an integer) and one singleton at S−3p. Write Q for the fixed square sum. The cubic total J as a function of p, up to an additive constant independent of p, is

    J(p) = −7p³ + 6Sp² + (Q−7S²)p/4 + constant.

This is the change of coordinate in the linked signed-center formula, with j=S/7−p/2. In particular 4(J(p)−J(q)) is divisible by p−q. Also every second divided difference on three distinct integer center parameters is an **integer**, as the affine term vanishes and the remaining two coefficients are integers.

Suppose three consecutive totals occur. Order the three different center parameters, and call the positive spacings a,b. If the output order is monotone, then a,b divide 4 and a+b divides 8; the only possibilities are a=b∈{1,2,4}. If it is not monotone, then a,b respectively divide 4 or 8 in some order, and a+b divides 4. So again a=b, now in {1,2}. But the second divided difference in that case is ±3/(2a²), contradicting integrality. Thus every triple is monotone and equally spaced.

Its second divided difference is zero, hence 6S=7(p₀+p₁+p₂)=21p₁. The middle parameter p₁ is even and S is divisible by 7. Translate all centered indices by −S/7. Fixed-moment differences are translation-invariant, and the virtual normalized sum is now 0 with parameters (−a,0,a). The difference between a and 0 gives Q=28a²±4/a. Positivity need not hold in the normalized chart; a common positive translation always restores it if the integer offsets exist.

## Six candidates, three valid, none distinct

For each parameter p, use doubled offsets (u,v,w), which must have parity p, and satisfy u²+v²+w²=2Q−21p² in the normalized chart. Here are all possibilities:
    
| a | Q | central norm | outer norm | diagnosis |
|---:|---:|---:|---:|---|
| 1 | 24 | 48 | 27 | valid with repeats; center only (4,4,4) |
| 1 | 32 | 64 | 43 | valid with repeats; center only (0,0,8) |
| 2 | 110 | 220 | 136 | no central solution: divide by four to get 55≡7 mod8 |
| 2 | 114 | 228 | 144 | valid with repeats; outer only (0,0,12) or (4,8,8) |
| 4 | 447 | 894 | 558 | impossible: Q odd at even S |
| 4 | 449 | 898 | 562 | impossible: Q odd at even S |

A zero or repeated absolute offset repeats an index. The small norms in the table are certified by enumerating three nonnegative sorted magnitudes; the valid rows are also realized, for example with outer triples (1,1,5), (3,3,5), (4,8,8) and center triples (4,4,4), (0,0,8), (4,4,14) respectively. All statements allow centered indices to be translated high enough to make the tetrahedral numbers positive.

For sharpness at two, take A=20 and K=391 in the original signed-center formula, with j=1 and 2. The positive centered-index lists are (4,7,18,20,26,31,34) and (3,9,17,19,27,32,33). Both have S=140 and Q=3582; their tetrahedral totals differ by one. By the [fixed-moment affine transfer](https://github.com/eliottcassidy2000/math/blob/b4ad7daf6023fd82fdda1e2f138837ad6c0abc8d/research/pollock-fixed-height-octahedral-cubic-rails-from-tetrahedral.md), two is also sharp on the natural fixed-fiber step-four octahedral progression. This is a named-chart obstruction, not an exclusion for unrestricted seven-term Pollock.

The slot saving in the [13-index two-star chart](https://github.com/eliottcassidy2000/math/blob/3807a66507200de9bdb413e8b253859ca38465b0/research/pollock-thirteen-distinct-fixed-moment-singleton-cubic-interval.md) works precisely because the one remaining fine-star radius can still vary at a fixed coarse address. In a lone star, no such independent integer mark exists.

# Project Zeros: exact local defect budget for a scaled retraction

## Source ledger

Original archive mirror [P.M50779](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M50779.lean#L136-L172). For **Project Zeros**, the [reading edition alias index](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/f20031208292fad021f0f4433de15fa0b350dc5a/Edition/Index/Auxiliary.tsv) maps this file to [LocalMapDefectsAndReduction](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/f20031208292fad021f0f4433de15fa0b350dc5a/Edition/P/Auxiliary/L/LocalMapDefectsAndReduction.lean#L142-L178), not the similarly named FrobeniusLiftsAndPrimeDefects file used by the numbered projects. The reading-edition file on main matches this pinned blob.

| Original | Reading edition / interpretation |
| --- | --- |
| w373349, v569334 | mapIntMatrix, infKer: rational image and intersection with matrix kernel |
| w199037, w546686 | placeImage, localMapDefect: place lattice and extended nonnegative local defect |
| w299091, lines 136–139 | extendedLocalDefect_of_left_inverse |
| w084943, lines 140–153 | extendedLocalDefect_mul_add_rel |
| w374005, lines 157–172 | extendedLocalDefect_smul |
| w525198, lines 232–247 | scalar law for the global log-weighted defect |

## Consequence of the source identities

Suppose the integral matrices t and s satisfy st=dI, d≠0, and let S be a source subspace. For each prime p, write D_p(t,S) for the extended local defect, and r for the source relative dimension of S. Then
```
D_p(t,S) + D_p(s,tS) = v_p(d) r.
```
Indeed the rational kernel of st is zero, and tS intersects ker(s) in zero. The middle defect in the composition identity is consequently rel(0,0)=0, using placeImage of bottom (original line 73) and map of bottom. The defect of the identity is zero by the left-inverse declaration, so the scalar declaration applied to I gives exactly the right-hand side. In particular the two defects are finite and both vanish outside the primes dividing d. Summing with log(p) gives r log|d|, consistent with the independent global scalar lemma. This is a hand-checked deduction from the pinned statements, not a newly compiled Lean theorem or a construction of geometric descent.

The optimal denominator for a fixed full-column-rank t is its largest nonzero Smith invariant d_n. Indeed integral changes of bases turn t into a diagonal block with entries d_1|...|d_n and zero extra rows. Any s with st=dI forces d_i|d by its diagonal entries, and coordinatewise division realizes d=d_n. One certificate therefore attains the minimum budget at every prime at once, even though the split of the budget between the two maps can depend on S.

## Ordinary integral model: sharp refinement for restricted inputs

For a rational k-plane U⊂Q^n in an ordinary lattice, the index of t(U∩Z^n) in t(U)∩Z^m has p-adic valuation between the sum of the k smallest and of the k largest valuations among d_1,...,d_n. Both ends are attained simultaneously at all primes, using the first or last k Smith axes respectively. The same statement holds for k=0 with empty sums.

Proof: a basis of U∩Z^n has a primitive Plücker vector, since that lattice is saturated. The content of its image wedge is exactly the index in the saturated target lattice (apply Smith to the k image columns). After diagonalizing t, the wedge coordinates are multiplied by products d_I of k different entries. Every nonzero coordinate has valuation at least the lower bound, and some input wedge coordinate is a p-unit, giving the upper bound. The coordinate planes attain equality. For instance t=diag(1,6,30,90) on k=2 has possible indices including 6 and 2700 as simultaneous extrema, whereas the uniform denominator budget uses 90². This stronger exterior-power statement is proved here for ordinary lattices only; it is not attributed to the abstract source axioms.

Replay of the k=1 specialization: for diagonals (1,6,m), m in {6,30,90}, check the valuation of gcd(a,6b,mc) on every primitive triple (a,b,c) in [-15,15]^3 at p in {2,3,5,7}. All 297,240 checks agree with the bounds.

The [Markoff extension gate](https://github.com/eliottcassidy2000/math/blob/017b461556478eef58e5eb9c108c41b3a1733409/research/heraclitus-markoff-extension-first-distinguishing-degree.md) and this identity read complementary prime directions: a finite-field extension tower at characteristic p detects only prime-to-p Smith obstructions, whereas the local defect at p charges precisely the p-part of a scaled left inverse. A structural comparison does not identify their underlying objects.

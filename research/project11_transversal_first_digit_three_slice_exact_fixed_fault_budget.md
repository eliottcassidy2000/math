# First-digit transversal readers: an exact three-slice fault budget

The [single-scalar gradient obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5820c5043f064e145052764c51eb796f9a1cae13/notes/project11-transversal-single-scalar-sharp-witt-delay.md) is about comparing equal reads. The [independent four-read result](https://github.com/eliottcassidy2000/math/commit/cbfbf41a54dc56f843d4a2e6667a3d0833f052ca) allows different polynomials and an arbitrary decoder. Keeping that stronger observer, but using fixed questions on exactly three named slices, the sharp prices at the first departure digit are:
```
                          clean     one erasure    one wrong scalar
q=4                         4            5                7
q≥5                         4            5                6
```
Each query reads one integral polynomial scalar of **one point**, modulo p^(k+1), and its whole symbol can be wrong. No question combines two points. The anchor is not supplied at the last digit. The upper bounds use linear reads; the lower bounds hold for all fixed integral polynomial banks with arbitrary decoding. This operates on the marked common-deleted-line model, not the unmarked incidence count or the Lean pivot.

## The local four-dimensional comparison

Take k≥1. As in the gradient model, a genuine transversal with transverse coordinates w has constant address; a candidate line can be tilted so that its first nonzero transverse departure is p^k u. At the first digit, the three addresses have the form w+p^k(Δ+t_i u) modulo p^(k+1), where t_i are the prescribed three distinct parameters in Fq. This holds for actual lines: start in the first slice, vary the anchor and the transverse projection of the direction independently, and note that a perturbation of an intersection parameter by p^k only affects the address at order p^(2k). Thus every (Δ,u) in Fq²×Fq² is realizable at the stated digit. The genuine-vs-tilted target is u=0.

Linearizing a fixed polynomial query at w gives the row [g | t_i g] on (Δ,u), with g its gradient row reduced mod p. The additive constants are the same for both alternatives. Any bank working with reply distance D must have the property that after deleting any D−1 rows no nonzero u is invisible. A set of at most three rows fails: if the anchor rows g span less than two dimensions, take a nonzero u annihilated by them all; if they span both, map the two slope coordinates into the quotient of at most three reports by that two-dimensional anchor image. Its kernel contains a nonzero u. This gives n≥D+3. For the linear upper bounds, a surviving four-row bank spanning the full four columns recovers the affine pair; the same unit minor gives the claim even when the initial anchor labels are not supplied.

## The exceptional size four

Clean recovery uses two independent coordinates on each of two slices. For one erasure use two reads at each of the first two slices and one at the third. Use the same two independent gradient directions on the first two, and a third direction on the last. Surviving four reads have either two full slices, or one full slice and two distinct gradient lines on the others. In the second case subtract the anchor element determined by the full slice and solve for u using two independent directions. This is just lifting a unit minor, not multiplication between point-read reports.

With one wrong symbol, distance at least three is necessary and sufficient for deciding the target. If n=6 there must be exactly two reads per slice: otherwise some four retained reads lie three at a common slice and one at another, and a slope invisible to the latter can vanish at the former. Within each slice the two directions must be independent; otherwise retain those plus the two at one other slice to get a deficient bank. More strongly, the directions from different slices must be disjoint: retain a full third slice and one common direction from each of the former two, and that common direction misses a slope. Thus six distinct projective directions are required, impossible in F4 where there are only five. Over q≥5 choose six distinct directions, which suffices by taking any four retained reads as above. Over F4 take 3+2+2 reads: choose any three distinct directions in the large slice and choose four disjoint directions across the two small slices. Any five retained rows contain two full independent slices, or a full large slice with a distinct single row in each small slice. This gives seven, and also establishes the two-erasure price. The same counting applies even when different polynomial scalars have different gradients.

## Exact distance formula for a fixed bank

For each slice i let n_i be the number of nonzero-gradient reads, and m_i(ell) the multiplicity of a projective row direction ell there. Zero gradients contribute nothing to distances in this fiber. Put n=Σ_i n_i. The distance between the genuine and non-genuine report classes is the minimum of:
```
min over distinct j,k: n_j+n_k − max_ell(m_j(ell)+m_k(ell))
n − max over pairwise distinct ell_0,ell_1,ell_2: Σ_i m_i(ell_i).
```
To see the first case, allow Δ+t_i u=0 at one of the slices. The other two values lie on one nonzero line, so both vanish on the same row direction. If Δ is proportional to u but no slice value is zero, adding another slice's nonzero count cannot lower the minimum. If Δ and u are independent, the three values give three different projective directions, and every ordered triple of distinct directions occurs because PGL(2,q) is sharply three-transitive. Their annihilators give the second case.

One consequence beyond small fault counts is an exact rate at all balanced loads. The first expression, averaged across directions and across pairs, bounds the distance by 2n q/(3(q+1)). Putting m copies of every projective direction on every slice gives length 3m(q+1) and distance 2mq, attaining equality. The three-slice term records the geometric restriction lost in a generic linear-code bound. [Finite replay](https://github.com/eliottcassidy2000/math/blob/1aa58524491c94942c9646a0658bedc1eb26f661/04-computation/project11_transversal_three_slice_rank_one_fault_codes_20261215.cjs) checks the formula and displayed constructions over F4, F5 and F7, including 540 mixed banks.

The result isolates an observer restriction: a cross-point difference of two transverse coordinates can test departure without estimating the anchor, whereas the pointwise decoder has to allow the anchor motion in every fault pattern. None of these readouts asserts that the supplied common chart descends across primes.

## Adaptive F4 bank at the new digit, and the two-point contrast

In the single-new-digit chart (the old address is supplied, but Δ is arbitrary), **six adaptive pointwise reads** suffice over F4 against one wrong reply. Thus adaptivity removes the fixed-bank exception. Start with the first coordinate at slice zero. State (S₀,S₁) contains the 256 four-coordinate inputs with zero and one disagreement. For a query and answer with truthful set H the update is (S₀∩H, (S₀∖H)∪(S₁∩H)). Stop when the union contains only one target label. The [replay](https://github.com/eliottcassidy2000/math/blob/04c9269850adff22150d2ea2183b884b14a2888c/04-computation/project11_transversal_f4_adaptive_six_read_tree_20261215.cjs) searches the 15 pointwise linear forms and succeeds in five more reads on each of the four first-answer branches. This is a finite construction over F4, not an adaptive algorithm for recovering the entire unknown lower-precision word.

Five adaptive reads are impossible, even with arbitrary integral polynomials: follow the first three truthful replies of a genuine input. The anchor/slope rank argument gives a tilted input matching all three. For the fourth reply use the genuine input's answer, and for the fifth the tilted input's answer on the resulting branch. The combined transcript requires at most one wrong reply on either input. If the protocol stops earlier, truncate the same indistinguishability argument. This gives exact six for one lie on the supplied-prefix chart, and avoids applying an ordinary recovery sphere bound to a decision target.

If each query is allowed to combine **the same two distinct named points on the candidate line**, the minimum fixed length for distance D instead becomes
```
D + ceil(D/q).
```
Indeed their address difference supplies a unit multiple of the slope at the first differing digit. Each linear combination can therefore take any desired row direction on u, eliminating Δ. Balance the row multiplicities over the q+1 projective directions; the minimum response weight is n−ceil(n/(q+1)), giving the formula. Conversely restrict Δ=0 and compare to the reference genuine input. At the first digit every polynomial of the supplied two points still induces one linear row on u. A zero row only weakens it, and averaging the kernel directions forces the same upper bound on distance. Thus the pair-local fixed prices are 2 clean, 3 for one erasure, and 4 for one lie at q≥4; no query has to mix all three slices. A norm at a higher precision is a different observer.

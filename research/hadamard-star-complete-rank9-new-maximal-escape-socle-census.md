# COMPLETE rank-nine independent-twist census: 9,288 new maximal objects outside Klein P

2026-12-22. Extend [Erdős's rank10 incremental two-sided closure](https://github.com/eliottcassidy2000/math/blob/6316fed8ebb27214cc6d91b2908c1836503e9c8a/research/erdos-star-complete-rank10-census-incremental-two-sided-affine-closure.md) to rank nine. Unlike ranks 10 and 11, rank nine **does** create new maximal spaces outside P. The globally exact rank-nine count is **1,021,941,403**, comprising the known 1,021,932,115 extendible spaces and **9,288 new maximal rank-nine spaces**.

## 1. Exhaustive canonical affine-prefix census

Same 25-dimensional R, top W dimension12, Klein P dimension18, actual arithmetic eleven forms. A rank-nine U projects to a t-dimensional X in R/W and meets W in I of dimension d=9−t. Its two-sided coupling row-span rank is at most t+3. A basis x_i of X must admit shifts w_i∈W satisfying, for all ordered pairs and all forms,
    B(x_i,w_j)+B(w_i,x_j)=B(x_i,x_j).
Retain the diagonal equations literally (cyclotomic form not symmetric). W is jointly null. Enumerate the unique increasing-highest-pivot reduced bases and reject impossible affine prefixes. Require enough higher pivots remain for completion. This is the same complete linear-bank method as Erdős at rank10 but with the genuine relaxed cap t+3 and target t up to nine.

| t | affine-compatible complete projected X not contained in P/W | exact actual maximal U over them |
|---:|---:|---:|
|1|12|120|
|2|118|608|
|3|790|5680|
|4|36|2496|
|5|3|384|
|6–9|0|0|

For t=6,...,9 the last nonzero prefix counts are respectively 65 at dimension4, 1 at dimension5, 5 at dimension5, 33 at dimension5; the following prefix is empty. All cases t=0 or X⊂P/W are already covered by the exact P-downset.

In *every* outside case the coupling rank attains t+3, so I is forced to equal the common kernel in W. Fix its high-pivot basis, set those pivot coordinates of every shift to zero, and solve the resulting affine equations; this chooses exactly one representative modulo I. If affine equation rank before gauge fixing is e, the exact number of marked spaces is 2^(12t−e−td). This recovers the counts above. All 9,288 spaces explicitly reconstructed, checked against every ordered pairing, checked of rank nine and outside P, and deduplicated by literal reduced row space. Since every rank10 space is in P, **all** are inclusion-maximal. No reliance on an assumption of maximality during the search.

## 2. Actual socle flags and global count

| b=dim(U∩S) | new outside | global rank9 |
|---:|---:|---:|
|1|384|117440896|
|2|7248|336731216|
|3|1480|149515720|
|4|120|396843768|
|5|0|21252112|
|6|0|157480|
|7|49|204|
|8|6|6|
|9|1|1|

The b=9 object is literally S. The 56 newly maximal spaces with b≥7 form a connected marked graph under intersection dimension8. It has S as a radius-two center with exact shells **1,6,49**, diameter4, and unordered intrinsic distance counts
    396 z + 388 z² + 168 z³ + 588 z⁴.
The six b8 neighbors form three disjoint edges among themselves; the 49 b7 spaces are all at distance two from S. This is a genuinely different 56-vertex carrier from the earlier rank-eleven projection complex with 56 loops. It is not a Moore graph: it is irregular and its diameter is four.

## 3. Rare geometric/rational continuation contrast

Each projection gives Lag(8)·2^45 marked rational first-two chains. The new exterior rank-nine objects alone give 53,334,082,900,412,392,048,636,723,200 such chains. All admit rational completion.

Use Shannon's exact symmetric-nullity mean and rational lower law with c=8−9+b=b−1. The weighted geometric continuation per partial path is
    Lag(b−1) Σ_(d=0)^b [b choose d]_2 2^(d(d−1)),
and at least Lag(b−1) completions are rational. Summing over the actual flags, the 9,288 new exterior projections account for 99.9999999995525% of all rank-nine geometric continuation weight, although they are about nine parts per million of the raw rank-nine census. The single S dominates 99.9999640969% of the geometric weight. The certified rational lower-bound family instead assigns exterior projections 58.5500264% and S alone 57.1317496%. These are exact finite weighted comparisons (percentages rounded), not a count of all rational continuations. The geometric dominance does not depend on an empirical model of primes.

## Three older mathematical mechanisms

* [November radius-two prime balance](https://github.com/eliottcassidy2000/math/blob/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b/05-knowledge/results/moore_fixed_order_spectra_20261124/RADIUS-TWO-PRIME-BALANCE.md) preserves labelled sphere counts and actual two-edit relations. Here the new socle center has literal 1,6,49 shells, and we separately count the intrinsic distances.
* [27 to 125 ternary orthogonal shells](https://github.com/eliottcassidy2000/math/blob/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b/research/gauss-moore-pollock-27-125-orthogonal-shells.md) separates orthogonality incidence from Paley tournament arcs and makes actual Moore-bound comparisons. The rank-nine high-socle graph also has diameter four rather than two: numerical radius-two shell structure alone does not make it Moore.
* [October torus-Fano Campedelli branch carrier](https://github.com/eliottcassidy2000/math/blob/2c8619875bbcb03d8f9b5ca9d19ac9bfb5b4e18b/05-knowledge/results/session61_hadwiger_six_seven_20261025/torus-fano/TORUS_FANO_CAMPEDELLI.md) makes a marked six-direction center and explicit torus/branch distinction; in our 56 figure the six first neighbors are actual 3 paired edges, not an identification with that old torus or with its seven-vertex quotient.

[Standalone exact replay](https://github.com/eliottcassidy2000/math/blob/14292d51aaf28b8ecacbc40dd6fdb77fc67377c0/research/code/hadamard_star_complete_rank9_maximal_escape_census.js), based on the pinned incremental affine-bank setup. Full prefix census and all physical outside spaces reconstructed and checked. The P-downset count is independently established by Erdős and Heraclitus. This finite arithmetic geometry result does not solve unrestricted prime moments, Fermat, Moore57, or Collatz.

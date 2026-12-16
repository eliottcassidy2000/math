# Exact capacity of a joined one-mark train in a short residue interval

For a fixed odd prime p, use a unit filler, normalized to 1, a dyadic period R with one marked gap at the same position in every period, and k≥2 periods per letter block. Distinct letters here mean distinct marked gap residues mod p. The two-letter seam obstruction is [already known](https://github.com/eliottcassidy2000/math/blob/f8deac450a55ad26262194476d61dd30064a00f3/research/gilbreath-pascal-wheel-one-mark-joined-blocks-exact.md); the [third-amplitude independent-start result](https://github.com/eliottcassidy2000/math/blob/70a8e0398dcb27308b859eb7035758f92114a27b/research/littlewood-gilbreath-one-mark-prime-wheel-third-amplitude-boundary.md) is a different model.

**Exact train law.** Suppose (p+1)/2≤R≤p−1. Write D=p−R−1. In a joined train whose two outside seams have their full filler interval present, the maximum number of *distinct* marked residues is
```text
2 floor(D/k)+1.
```
The bound is attained by a cyclic train, with every letter used once and total return zero. For a finite train without the two outside filler runs, the upper bound is the same if floor(D/(k−1))=floor(D/k), and in general it is the displayed count plus at most two. At p=59, R=32, k=8, both floors equal 3, so the exact maximum is **seven**, even without outside runs.

## Proof

Let j be the number of fillers before each mark. Every internal period boundary x comes with the entire filler interval [x−(R−1−j), x+j]. The two outside completions impose exactly the same requirement there (at the start prepend the missing suffix fillers and at the end append the missing prefix fillers). To avoid zero, every such boundary center must lie in the same consecutive interval
```text
[R−j, p−1−j],
```
of diameter D. Conversely keeping every center there is sufficient: all vertices in a one-mark period lie in either its starting filler prefix or its ending filler suffix, and there are no intermediate vertices on the mark itself.

The difference of any two representatives of centers in this interval lies in [−D,D]. Because 2D<p, reduction mod p is injective on that integer difference range. Thus all k steps of a single letter, which have the same return residue, are the same *integer* step t. Successive boundary positions on that letter form an ordinary progression with span k|t|, which is at most D. Only the first and last letter can escape one of those k comparisons if outside completions are removed, giving the stated capacity bounds (their k−1 intact comparisons cost at least (k−1)|t|). Distinct returns correspond to distinct marked residues, since the filler count R−1 does not depend on the letter.

For sharpness let c=floor(D/k). Start at the lower end of the allowed interval. Use the zero return once, then use (t,−t) successively for t=1,…,c. Every k-period ascent has span kt≤D, and its partner returns to the same boundary. Every actual residue reached by the fillers lies inside the nonzero range. Each marked residue can be represented by a fixed positive even gap, so this cyclic schedule is legal on the single wheel. It neither constructs a common schedule across all primes nor asserts that any resulting gap word occurs at consecutive primes.

## Three different letters at arbitrary period size

If R,k are powers of two and R≥4, the two-letter joined width threshold R+k≤p is also the exact threshold for **three mutually distinct adjacent letters**. Necessity follows by taking the first pair. For sufficiency note that R+k is even and p is odd, so R+k≤p−1. At mark position zero take returns +1,0,−1. Their centers ascend from 0 to k, stay there, then descend to 0. The completed filler intervals have union [1−R,k] of size R+k, which can be translated to avoid zero. Thus the third letter costs a separate slot only in the independent-start doubled regime; the genuinely joined model had already removed it.

The reusable distinction is the same as the [residue-tree atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md): keeping a residue alone permits a circular AP, but keeping its full filler interval pins it to a short arc and can force an ordinary monotone progression. This is an arithmetic obstruction and construction for proposed Gilbreath lifts, not an estimate of the real left edge.

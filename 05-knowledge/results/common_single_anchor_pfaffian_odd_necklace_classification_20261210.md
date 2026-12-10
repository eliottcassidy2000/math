# Common-single Pfaffian sectors are exactly odd binary necklaces

December 10, 2026. The [common-triple star](tournament_nine_mask_sharp_law_and_common_triple_pfaffian_star_20261210.md) and [common-pair cut](tournament_ten_mask_sharp_law_common_pair_pfaffian_cut_20261210.md) are the first two intersection cases in the signed mask bound. If the bad Pfaffian faces share exactly one coordinate, the next case has an exact normal form and an exact deletion law. At eleven masks this gives **44** signed-permutation classes, or **29** classes if the whole objective may also be negated. These counts concern the common-single sector only; they do not assert the eleven-mask maximum.

## The unique anchor and its anti-periodic word

Take a skew sign objective \(S\). Call a four-set bad if its Pfaffian has absolute value \(3\). Let \(a\) belong to every bad face. Removing \(a\) leaves a switching-transitive tournament: normalize a row, then the absence of bad faces through it says the rest has no cyclic triple. Choose a signing and order of the remaining \(m=r-1\) sites so that \(S_{ij}=1\) for \(i<j\) on them, and record \(w_i=S_{ai}\in\{\pm1\}\). For \(i<j<k\) the Pfaffian on \(a,i,j,k\) is
\[
 w_i-w_j+w_k.
\]
Thus bad faces are precisely \(a\) and a three-term alternating subsequence of the word.

Moving the first remaining site to the end and flipping its sign preserves the transitive comparison matrix there. Its effect on the word is the anti-periodic shift
\[
 (w_1,w_2,\ldots,w_m)\ \longmapsto\ (w_2,\ldots,w_m,-w_1).
\]
These shifts, together with global word negation, are all the equivalences preserving the anchor. To see this, the switching-invariant product of oriented signs on an ordered triple recovers its cyclic order in the transitive sign matrix. A permutation preserving all those cyclic orders is a rotation (after fixing the image of one site, the other sites have a fixed linear order). For each permutation the required row/column signs are unique up to common negation on the remainder. The anchor sign is also free. Global word negation is already the \(m\)-th anti-periodic shift.

Record the change bits \(e_i=\mathbf1_{w_i\ne w_{i+1}}\), with \(w_{m+1}=-w_1\). There are an **odd** number of changes, and \(e\) determines \(w\) up to global negation. The shift rotates \(e\), so these are exactly odd-weight binary necklaces. When the intersection is precisely \(a\), every equivalence is automatically anchor-preserving. If negation of the entire skew objective is allowed as well, reverse the order on the remainder to restore its upper-triangular signs; this reverses the necklace up to rotation. Thus one gets bracelets in that additional quotient.

## Which necklaces have exactly one common coordinate?

Cut immediately after a change. In that representation the usual linear run decomposition has an odd number \(j\) of runs, all with positive lengths \(h_1,\ldots,h_j\).

* With \(j=1\) there are no bad faces.
* With \(j=3\), every alternating triple selects one site from each of the three runs. The intersection of the bad faces is the anchor together with exactly the sites in singleton runs. Thus the strict common-single case has \(h_1,h_2,h_3\ge2\).
* With \(j\ge5\), there is no common site in the remainder. For at least seven runs, the first three and last three give disjoint alternating triples. For five runs they can intersect only in the third run, which can itself be avoided using runs \(1,2,5\).

In particular, this recovers the earlier common-triple star (two singleton runs) and common-pair cut (one singleton run) from a single rule. The total bad-face count for any such word can be read off without a Pfaffian computation:
\[
 \#\mathrm{bad}=\sum_{\substack{i<j<k\\i\equiv k\not\equiv j\pmod2}}h_i h_j h_k .
\]

## Exact count and deletion bookkeeping

With prescribed odd change count \(j\), the number of length-\(m\) necklaces is
\[
 N(m,j)=\frac1m\sum_{d\mid\gcd(m,j)}\varphi(d)\binom{m/d}{j/d}
\]
by taking the fixed words of each rotation. For the strict common-single part, sum this for odd \(j\ge5\), then add the three-run term
\[
 \frac{\binom{m-4}{2}+2\mathbf1_{3\mid m}}3
 \qquad(m\ge6).
\]
The latter counts cyclic triples of gaps of length at least two: subtract two from each gap and apply the three rotations to compositions of \(m-6\). At eleven masks \(m=10\); the change-count contributions for \(j=3,5,7,9\) are \(5,26,12,1\). The bracelet count 29 follows by adjoining reversal to the rotations; a compact replay is below.

Deleting the anchor always gives a transitive signed objective. Deleting a site elsewhere simply acts on its run: if the run has at least two sites, shorten it by one; if it is a singleton, erase it and fuse its two neighboring runs (they have the same sign in the anti-periodic cover). Apply the same odd-necklace test to the reduced sizes. This is an exact transition rule with natural multiplicities given by the run sizes, including for a cut straddling the linear boundary. It is stronger than counting deletions only by the size of the intersection.

~~~python
from itertools import combinations

m = 10
necklaces, bracelets = set(), set()
for j in (3,5,7,9):
    for P in combinations(range(m),j):
        gaps = [(P[(i+1)%j]-P[i])%m for i in range(j)]
        if j==3 and min(gaps)<2:
            continue
        w=tuple(int(i in P) for i in range(m))
        rot=lambda a:[a[i:]+a[:i] for i in range(m)]
        necklaces.add(min(rot(w)))
        bracelets.add(min(rot(w)+rot(w[::-1])))
assert (len(necklaces),len(bracelets))==(44,29)
~~~

The single-anchor problem is therefore a signed one-dimensional object before it becomes a geometric ray optimization. The remaining eleven-mask work is to bound the ray ceilings for these necklaces and for sectors with no common coordinate.

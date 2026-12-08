# Five active rows and one legal switch: bounded golden and Eisenstein selectors

**Result.** In the marked 1010-prefix short-guard tournament family, there are exactly **49 matched height pairs** through upper endpoint \(10^9\) using five active positive tetrahedral indices, moves of magnitude at most two, equal first and second moments, and ten distinct indices across the two boards. The earliest is \(2{,}294{,}691\to2{,}294{,}693\), on 21 tournament vertices. There is no assertion about the minimum over other tournament families or edit patterns beyond these stated hypotheses.

## 1. Vitali: retain the witness on the fiber, not just the observed value

The archive recovery reaches the [March 13 finite atom](https://github.com/eliottcassidy2000/math/commit/cc94fcbb3a9f9cdeca9809ae6aa76fcc704f6217), the [March 21 three-tower reflection](../../../07-reflections/the-vitali-atom.md) and [seventeen-atom survey](../../../07-reflections/seventeen-vitali-atoms.md), the [June 1 Vitali wall](../../../07-reflections/the-vitali-wall-measure-vs-set-and-why-the-core-needs-construction-not-measure-s551o.md), the [October certificate and coarse-observation separation](../vitali_selector_certificate_20261005.md), the [October 11 archive of 113 literal hits](../vitali_atom_recovery_20261011.md), the [December four-window Pollock patch](../pollock_vitali_four_window_atom_20261203/README.md), the [countable edge-erasure quotient](../micro_macro_descent_atlas_20261205/SECOND-DIFFERENCES-STAIRCASE-ERASURES-AND-VITALI-ORBITS.md), and the [named Gauss-shell pairing](../named_shell_hall_pairing_gauss_20261208.md). The four-window patch is the closest antecedent: retain the exact addresses of holes, since the sizes of two hole sets tell nothing about their intersection. The chamber method here likewise intersects sets carrying exact height labels. We also follow the [October fair frontier](../fair_frontier_extension_20261004.md): keep the original request and its checkable receipt when moving to a different chart. These are uses of old structural ideas, not claims of Vitali nonmeasurability or proofs of the older broad analogies.

Concretely the finite fiber contains the full ordered index trade and the actual tournament payload with the two arc orientations. Quotient only by simultaneous reordering of rows that share the same displacement, never by a moment or a path total alone. Choose the least maximum index, then lexicographically least canonically ordered rows and least payload, **after** the two guarded fibers have been joined at the same integer. No choice axiom is needed. Hall's theorem is useful when matching independent source rows to target rows, but row-by-row neighbors cannot by themselves impose a cubic total: the norm and exact height filters must be applied to the whole tuple.

## 2. Complete inverse for the bounded active edit class

Write \(F(z)=(z^3-z)/6\). Fix gap \(g=+1\) or \(-1\) in tetrahedral units. If all five displacements are nonzero with magnitudes at most two and sum zero, then after an overall sign and a permutation the only patterns are
\[
e=(1,1,1,-1,-2),\qquad e'=(1,1,2,-2,-2).
\]
To see this, choose the overall sign so three moves are positive. Their total is either 3 or 4, since the two negative moves can supply at most 4.

The first pattern is the one used for a **free** gap in the [older square-plus-correction construction](../chanpak_pollock_moore_overnight_20261201/POLLOCK.md). Rather than choose the gap and hope for the right height, solve its entire fixed-gap fiber with a divisor inverse. Subtract the common translation \(t=X_5\) from the starting indices. Put \(U=X_1+X_2\), \(d=X_2-X_1\ge0\), \(r=X_3\) in these normalized coordinates. Equality of squares is \(e\cdot X=-4\), so
\[
X=\left((U-d)/2,(U+d)/2,r,U+r+4,0\right),\qquad Y=X+e.
\]
The cubic expansion gives
\[
g=(d^2-U^2)/4-(U+3)r-3U-7.
\]
With \(Q=U+3\) we must have
\[
Q\mid d^2-1-4g,\qquad r=\frac{d^2-(U+6)^2+8-4g}{4Q}.
\]
There is no \(Q=0\) for either sign, as then \(d^2=5\) or \(d^2=-3\). This inverse is reversible after checking integrality, equal parity of \(U,d\), and sorting the first two rows.

The two signs force different arithmetic. In the positive direction \(Q\mid d^2-5\), so apart from prime 5 every odd prime dividing \(Q\) is \(\pm1\bmod5\), by quadratic reciprocity. For the reflected direction \(Q\mid d^2+3\), odd primes apart from 3 must be \(1\bmod3\): a square root of \(-3\) gives a nontrivial cube root of unity. At the respective ramified prime \(5\) or \(3\) the norm has valuation at most one. These are filters on the marked row shape, not primality requirements on the tournament height. The reflected selector cannot be discarded: its first witness has \(d=12,\ Q=147=3\cdot7^2\).

The other pattern \(e'\) never gives an odd gap. Here square preservation gives \(e'\cdot X=-7\). In the same normalization write \(U=2m+1\), necessarily odd, so \(d\) is odd and \(X_4=m+r+4\). The expansion becomes
\[
g=(d^2-33)/4-4m-2(m+2)r,
\]
which is even, since every odd square is \(1\bmod8\). This eliminates the second pattern in both directions without a search.

## 3. Size and switch guards in the same procedure

For upper path-count cap \(C\), put \(B=\max\{z\ge2:2F(z)+1\le C\}\). Every index of a valid pair lies in \([2,B]\), and consequently \(d\le B-2\). For every \(d\) enumerate signed divisors \(Q\) of the corresponding nonzero norm, reconstruct the normalized rows, and throw away triples with a nonintegral index or any collision in \(X\cup Y\). For a surviving pair the **whole** real interval of allowed translations is
\[
2-\min(X\cup Y)\ \le t\le B-\max(X\cup Y).
\]
After putting the lower endpoint first (swap if \(g=-1\)), the lower sum is strictly increasing through this range. Thus an arbitrary prescribed lower height can be tested by binary search in each interval; an empty interval or failed height test gives an exact bounded rejection. The divisor count also bounds this whole chart by \(O_\epsilon(B^{2+\epsilon})\) candidate pairs, or \(O_\epsilon(C^{2/3+\epsilon})\) distinct heights, renaming epsilon. This is an actual sparsity obstruction to using these five-active bounded edits alone for universal coverage even before the tournament guard.

On the tournament side use the [actual six-site fork and its two-coordinate inverse](../moore_fixed_order_spectra_20261124/TWO-COORDINATE-RIGIDITY.md) as reconstructed in the [four-active overlap proof](../pollock_chanpak_first_non_cubic_overlaps_20261127/README.md). The inherited lower height at an eligible payload is
\[
H(v)=1662v-58q(v)+427,\qquad q(2v)=q(v),\qquad q(2v+1)=q(v)+\lceil v/2\rceil.
\]
Here \(v\) must start in binary with 1010, the other height is \(H(v)+2\), and \(v\le(C-429)/1604\) is a valid finite bound. To certify more than the inherited readout, construct the actual prefix using the bits of \(2v\), then the six-site block, the guard and last vertex, and the apex. Ordered core blocks send all arcs forward. The six-site reversed-edge masks are 177 and 181 (lexicographic pairs, low bit first), differing on precisely the third arc, \((0,3)\). The apex beats six-site positions 0,1,4 and the guard, and loses to the last vertex; its prefix contacts are the marked word. The first prefix bit is one. So the apex reaches every core site via the first prefix site and every core site can reach the apex via the last vertex; both boards are strong. The [replay](replay.js) splits paths at the apex and accumulates the last-before and first-after status across the ordered blocks, counting all compatible path orders inside the six-site block. This second count does not use the height recurrence.

## 4. Results and stopping boundary

The exhaustive replay gives:

| Upper path-height cap | Matched heights | Positive/negative norm lane |
|---:|---:|---:|
| 17,023,575 | 1 | 0 / 1 |
| 100,000,000 | 4 | 1 / 3 |
| 1,000,000,000 | 49 | 20 / 29 |

At the billion cap the list has 147 chart readings, three per matched height from the three interchangeable \(+1\) rows (or \(-1\) when reflected). Within each reading the replay checks ten distinct indices, the moment equalities, both exact cubic sums and both literal switch counts.

| Lower path height \(H\) | Payload \(v\) | Five lower indices | Five upper indices |
|---:|---:|---|---|
| 2,294,691 | 1,397 | 111, 123, 7, 153, 42 | 110, 122, 6, 154, 44 |
| 69,412,911 | 42,285 | 330, 402, 70, 468, 165 | 329, 401, 69, 469, 167 |
| 70,207,763 | 42,835 | 262, 312, 408, 414, 286 | 263, 313, 409, 413, 284 |
| 73,371,583 | 44,927 | 248, 338, 448, 228, 401 | 247, 337, 447, 229, 403 |

For the first witness the maximum index is 154, the index sum is 436, and the tetrahedral totals are 1,147,345 and 1,147,346. Its octahedral totals are 4,589,816 and 4,589,820 by \(O(z)=4F(z)+z\). The board has 12 prefix vertices and nine further ones. Here the number 21 counts vertices, not paths. In the positive lane, \(Q=5,\ d=10a\) gives the explicit normalized starting five-tuple \((1-5a,1+5a,5a^2-3,5a^2+3,0)\); \(a=5,t=286\) is the listed positive match.

Run **node replay.js** for the whole billion-cap list or **node replay.js 17023575** for the smaller boundary. No inference of infinite overlap, unrestricted Pollock coverage, or arbitrary Chan–Pak heights follows. The next structural move must change the finite set of permitted edits or the shapes of the tournament guards rather than treating another congruence as a substitute for a bounded representative. That is the real distinction between the preceding five-row local theorem and this finite absolute landing.

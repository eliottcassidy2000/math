# Monotone cyclic frontier slices satisfy the sharp cosine bound at every odd prime

There is a second route past column-boundedness. The [Eulerian proof](https://github.com/eliottcassidy2000/math/commit/d0411c5f85af12830db97ee1ca86610cc8ae649d) uses the fair column budget; here a discrete concavity argument gives the exact rate for *all* weakly monotone degree-one cyclic slices, including examples with column surplus. The hypotheses below concern how the prescribed cyclic address order is used. They do not include arbitrary slices.

A weakly monotone degree-one slice g on Z/p has a nondecreasing integer lift g~ with g~(x+p)=g~(x)+p. Equivalently its cyclic steps d_i are nonnegative integers with ∑d_i=p. A reversed weakly monotone degree-minus-one slice can be put in this form by negating the output, which leaves its folded count matrix unchanged. A monotone permutation has all d_i=1 and its folded matrix pI. At R=1 among all other weakly monotone slices, and at any radius whose slices all satisfy this common cyclic convention, the maximum rate is

    1 − (2−2 cos(π/p))/p^R.

One canonical single edit and otherwise dihedral slices attains it.

## Use the integer mass, not just Jensen

Let v(a)=sin(πa/p) on 0≤a≤p. This automatically has v(a)=v(p−a) and v(0)=v(p)=0, so it is the positive test vector on folded nonzero increments with the lost pairs extended by zero. For a nonzero folded a the output difference on the lift is the a-step window sum s_i=d_i+⋯+d_(i+a−1), in [0,p] with mean a. These integers cannot all equal a unless the slice is a permutation: equal successive window sums would give d_i=d_(i+a), and a generates the prime cyclic group.

Strict discrete concavity now gives

    ∑_i v(s_i) ≤ (p−2)v(a)+v(a−1)+v(a+1)
               = [p−(2−2 cos(π/p))] v(a).

Indeed, smoothing two entries separated by at least two units increases their sine sum strictly; until the last nonconstant balanced tuple, the process can always be chosen to stay nonconstant. Equivalently, the centered integer errors have at least one +1 and one −1, and the smallest possible sine penalty is achieved by exactly that pair and zeros elsewhere. This is stronger than ordinary Jensen, which would only return p v(a). Equality in a given row requires just that pair of unit errors. The Perron bound follows from the common positive vector v and survives averaging: each nonpermutive monotone slice pays the full path gap, not just a fraction of it.

This includes genuine surplus slices. For instance the cyclic step word (3,0,0,2,0,1,1) at p=7 has more than one collision and can be checked directly against the fair column test; more generally nothing in the proof uses column counts. A short definite example is g=(0,0,0,1,1,1,2) modulo 7: column 1 alone has 3·3+3·1=12 edges, above the fair seven, and the cosine bound still applies.

## Equality on one slice recovers the edit

At an equality eigenvalue, take a nonnegative left Perron vector. Every row in its support must have equality in the displayed common-vector bound, and its support is closed under nonzero outgoing transitions. An equality row has transitions to its folded a±1 neighbors (except killing at zero), so the support must contain every folded increment. In particular at a=1 the step word has one 0, one 2, and otherwise ones. At a=2, if those defects are not cyclically adjacent, the two two-step windows containing the zero and the two containing the two are disjoint; they produce four deviations instead of two. Thus equality forces the two defects to be adjacent (p=3 is immediate). This is exactly a single edit of a cyclic unit shift or its reversal. At any radius, two or more bad slices already lose more by the same pointwise bound. All the remaining monotone permutive companions are dihedral, so the equality family within this class is the canonical one.

The transferable principle is that a preserved *lifted mean* plus the discrete concavity of the path ground state dominates an absolute column budget. It may also handle further slices with suitably coherent signed lifts of their output differences, even when no literal degree-one monotone chart survives.

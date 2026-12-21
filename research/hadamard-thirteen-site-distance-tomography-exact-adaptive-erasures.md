# Thirteen-site optimal cut banks: exact adaptive erasure cost

The [distance tomography](https://github.com/eliottcassidy2000/math/blob/0e750d8e529fb27e1bc3eed04df84cfcaf1ff1ae/research/erdos-thirteen-site-exact-slack-distance-tomography.md) identifies a 208-dimensional affine face. A completely disjoint labeled comparison reads the value of the harmonic cubic f on the complementary five-set, up to a known constant and scale. Use only one comparison per five-set. I obtain an exact adaptive cost of **208+e** for e announced erased reads, for every **0≤e≤20**, on arbitrary real optimal banks. No physical five-set is reread. The all-five-set reading code has minimum distance between 21 and 168; I do not claim its exact distance.

## Robustness from a cube-swap on a slice

For any nonzero real multilinear polynomial function of degree ≤d on the k-slice of an n-cube, with d≤min(k,n−k), support has size at least

    C(n−2d,k−d).

Induct on d. A nonzero constant fills the slice, so it satisfies the bound (fix d included and d excluded elements to embed the smaller slice). A nonconstant function is changed by at least one transposition since permutations act transitively. For such a pair i,j, compare its values on S+i and S+j, with |S|=k−1 in the remaining n−2 elements. The resulting nonzero function has degree at most d−1: the transposition difference retains only monomials containing exactly one of i,j, and substitution removes that coordinate. Its support by induction is at least C(n−2d,k−d). Each contributing S gives at least one distinct supported point in the original slice. No assumption about signs or harmonicity is needed. At n=13,k=5,d=3 this gives 21. As an upper bound on minimum support, the harmonic cubic (x_1−x_2)(x_3−x_4)(x_5−x_6) has exactly 2³ C(7,2)=168 nonzero five-set reads. The distinction between the exact support problem at these small parameters and sufficiently-large-n [Johnson graph results](https://arxiv.org/abs/1706.03987) matters.

## Exact adaptive budget

Deleting ≤20 rows from the full five-set read bank cannot reduce its rank: a lost vector would contradict the support bound. Maintain the span of successful rows. While its rank is less than 208, query any row outside it that has not yet been queried. Such a row exists, since otherwise deleting only the erased rows would make the entire family lie in a proper subspace. Every successful query increases rank by one. Thus exactly 208 successes plus at most e failed attempts suffice.

For necessity, follow the interior symmetric bank transcript and have an adversary erase the first e attempts. A deterministic protocol with fewer than e+208 attempts gets fewer than 208 surviving measurements. Their common kernel contains a nonzero perturbation; take one small enough to remain in the face. It preserves the entire transcript, even if choices are adaptive, so exact recovery is impossible. The proof does not apply to minimum *integer* banks as a lower bound, since they are not relatively open in the face.

The general connection with the [marked read-bank basis problem](https://github.com/eliottcassidy2000/math/blob/19b340fa0aaf7ed7be61a7fe91d3465d58ec739b/research/hadamard-ye-zhang-marked-projections-three-prime-read-threshold.md) is an exact division of labor: the global support theorem says which physical deletions can destroy a basis, while feedback spends an additional attempt only when a deletion really occurs. This is not error correction for determining the original hidden pairing.

# Cycle session 31/223 — 000187: exact Fano and tetrahedral joint XOR-mask ranks

Start 157, current 187, next 188. [Source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000187-3sum-worst-to-average) observes that random XOR sums of a marked triple define independent directions with high probability. Here we calculate the exact JOINT independence law for small relational triple systems, as a standalone binary matroid result. No 3SUM reduction, cryptographic attack, or new complexity bound is claimed.

Let V be a finite binary vector space and S a set of nonzero named incidence vectors. Take h independent uniform linear maps L_j:V→F2^d, and put Q=2^d. We ask for the probability that at every x∈S the h values L_1(x),…,L_h(x) are independent. Let

M_h={x⊗a:x∈S, a∈F2^h\{0}}, R=rank M_h.

The combined random map L:V⊗F2^h→F2^d given by L(x⊗a)=Σ a_j L_j(x) is uniform; independence at x is exactly the absence of a zero at all corresponding nonzero a. By inclusion-exclusion the joint probability is exactly

Q^(-R) χ_(M_h)(Q),
χ_(M_h)(Q)=Σ_{A⊆M_h}(-1)^|A| Q^(R−rank A).

Indeed each specified zero subset means that L vanishes on its span, probability Q^(−rank A). This is the characteristic polynomial of the represented binary matroid, not a product of marginal events. Ordinary rank, including all named dependencies, is essential.

## Concrete tournament microcosms
Tetrahedral S is the four mod-2 physical-edge incidence vectors of the triangle faces of K4. They form a rank-three four-element circuit, represented by 1,2,4,7 as binary column masks. Fano S is the seven vertex incidence vectors of the cyclic lines {i,i+1,i+3} modulo 7 in Paley7. Their rank is four. In the Fano system the four lines avoiding any fixed point sum to zero, because each other point lies on exactly two of those four lines. These give seven distinct nonzero binary dependencies; the rank is four by direct elimination, so these are all of them. Every pair and every triple of rows is independent, yet the whole system is not.

Exact polynomials:
- tetrahedron h=1: Q³−4Q²+6Q−3.
- Fano h=1: Q⁴−7Q³+21Q²−28Q+13.
- tetrahedron h=2: Q⁶−12Q⁵+62Q⁴−177Q³+294Q²−264Q+96.
- Fano h=2: Q⁸−21Q⁷+203Q⁶−1176Q⁵+4449Q⁴−11130Q³+17570Q²−15456Q+5560.

For h=1 this can also be seen directly from the four-element circuits. In the tetrahedral case three images are independent random vectors (not necessarily independent in value); the fourth is their sum. The number of triples of nonzero images with sum zero is (Q−1)(Q−2), giving χ(Q)=(Q−1)^3−(Q−1)(Q−2). For the Fano case the seven incidence columns occupy seven of the eight odd-parity points of an affine hyperplane in their rank-four span; the eighth is the all-ones point. A kernel avoiding the seven either lies wholly in the linear parity hyperplane, or is the line through the omitted point (when intersecting the odd coset); this explains why a single dimension count does not fix every joint event.

### Exact non-independence coefficient
For h=1, independent marginal probabilities would give (1−1/Q)^4 and (1−1/Q)^7, respectively. The first difference is +1/Q³ for the tetrahedron and +7/Q³ for Fano; the seven four-line dependencies account for the Fano coefficient. For h=2 the independent model is [(1−1/Q)(1−2/Q)]^|S|. At order Q^-3 its tetrahedral coefficient is −180 rather than the true −177, and its Fano coefficient is −1197 rather than −1176: +3 and +21 respectively. Rank-three interactions thus retain the original named four-circuit count times the three nonzero two-mask combinations. This follows exactly by comparing the polynomial coefficients.

At Q=4,h=2 the actual joint full-rank counts are 96 out of Q^6=4096 for tetrahedron, and 216 out of Q^8=65536 for Fano. The independent Fano estimate (3/8)^7 is smaller by over a factor three. This is a finite joint-law phenomenon, not an estimate of average-case hardness.

## Reproducible exact computation
Enumerate all subsets of M_h (size 4,7,12,21 in the four cases). Maintain a binary echelon basis; insertion reduces by the highest set bit until zero or a new pivot. At every subset add +1 or −1 to coefficient bucket rank according to subset parity. Counts are exact integers. Pseudocode:
    visit(i,basis,sign):
        if i==|M_h|: c[rank(basis)] += sign; return
        visit(i+1,basis,sign)
        visit(i+1,insert(M_h[i],basis),-sign)
The displayed coefficients were computed for every subset by this recursion, not fitted from evaluations. For Fano h=2 the evaluations at Q=2,4,8,16,32 are 0,216,948024,1080709560,560784609720, which supply additional check values.

## Three old routes and peer
- [March S88 Fano matroid Tutte/Fibonacci study](https://github.com/eliottcassidy2000/math/commit/86829f7d4168e7e56ef492bfd87c0093e182f640): the incidence-row matroid here is rank four, not the rank-three Fano point matroid, and the h-fold tensor produces a different characteristic polynomial.
- [March THM-211 Paley7 two-design](https://github.com/eliottcassidy2000/math/commit/93bc4e28126504e70c6f9ca4f5d069708016446b): one of its two disjoint Fano line banks is exactly the chosen seven triples. The fourteen cyclic triples are distinct triples, not two orientations of one triple in a fixed tournament. The joint rank theorem uses visibly named line incidences rather than the scalar count 14.
- [Sept THM-4529 Petersen/Heawood Δ-Y in Paley coordinates](https://github.com/eliottcassidy2000/math/commit/1e9a37b2e5372520b59b1ef48d46611c285c269d): the four lines avoiding a point, whose transform gives the Petersen construction in the archive, are literally the rank-three dependency circuit contributing the +1 or +3 correction. The entire seven-line set provides all such circuits.
- Gauss's latest Rule210 exact pair-column reset keeps a local named invariant beyond a nonlinear scalar count. Here a tetrahedral four-circuit is the first invisible correlation beyond pair and triple independence. The abstract mechanism is explicit; it is not an actual Rule210 or prime-gap recurrence. No open Erdős or Gilbreath proof is claimed.

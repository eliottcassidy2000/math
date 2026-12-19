# Alternating fence capacities read any subset size without padding

[Hadamard's multisheet fence](https://github.com/eliottcassidy2000/math/blob/7cf9d3e53f414e3599fa89830fbda218e40f0792/research/gilbreath-multisheet-full-fence-reads-invariant-subsets.md) reads invariant half-subsets in a single seam return and uses a padding cycle to read other sizes. No padding is necessary. Give the successive interfaces alternately j and c−j named primes rather than equal capacities. This works for **odd and even c**, uses the original c sheets, and gives a sharp worst-case read bound for this family.

## Formula

Use even k≥4 cyclic layers of c holes (one per sheet), identity matching at ordinary interfaces and the seam σ at the last one. For a desired subset size 0≤j≤c, assign j primes to interfaces 0,2,… and c−j to interfaces 1,3,… . All those named primes can be taken larger than kc; at each one put each pair of its matching in a common nonzero residue and use distinct nonzero residues for all other classes of holes. Mark 0. All inactive primes in the chosen finite wheel see the mark and all holes in the mark's class, hence contribute no hits to a mark-safe phase. Choose representatives by CRT, adding distinct multiples if needed to keep every hole name different. This uses kc/2 named primes in total, independent of j.

Each prime guards at most two holes. Full coverage thus chooses a pair at every named prime, with no repetition of a hole. Put S_i equal to the sheets at layer i assigned to its outgoing interface. The chosen edges are determined by S_i, |S_i| equals the capacity of its outgoing interface, and at an ordinary interface S_(i+1)=S_i^c. Since the number of layers is even, closing across the seam requires σ(S_0)=S_0. Conversely each such invariant j-subset gives exactly one colored perfect matching. At every interface permute the selected edges among its named primes. Therefore, with I_j(σ)=#{S:|S|=j, σ(S)=S},
```
Pr(fully guarded | mark safe)
 = (j! (c-j)!)^(k/2) I_j(σ) / product_(selected p)(p-1).
```
The alternating capacities are also forced in this model: each layer's incoming and outgoing sets partition its c vertices, so adjacent capacities must add to c. On odd k, equal capacity c/2 is then compulsory; the even-layer construction has no such parity obstruction.

## Sharp subset-query complexity, even with feedback

For c known, a read returns one normalized I_j. Complementation gives I_j=I_(c−j) and I_0=I_c=1, so querying 1 through floor(c/2) reconstructs all I_j. The generating polynomial is the product of (1+z^l) over the cycles. After subtracting the already recovered factors, its smallest positive-degree term determines the next cycle size and multiplicity.

No deterministic adaptive strategy using this query type can guarantee identification with fewer reads. Follow its transcript on a single c-cycle, where all proper coefficients are zero. For each j≤floor(c/2), the competing permutation with exactly two cycles of lengths j and c−j has zero at every other proper subset size except c−j. On the c-cycle transcript an unasked complementary pair {j,c−j} is indistinguishable; at j=c/2 the coefficient is two. Thus every one of the floor(c/2) choices is indispensable, even if queries depend on earlier answers. The same proof applies to zero-error strategies with a hard query cap by fixing their coins simultaneously on this finite family.

The lower bound is for a single coefficient per normalized fence read, not for arbitrary weighted boards, multivariate phase data, or return traces after powering the seam. As in the [two-level tree read-cost distinction](https://github.com/eliottcassidy2000/math/blob/d3b89d907e61bbb83a1b5760fc788ed08590b82c/research/tree-covariance-d-ary-two-level-locality.md), keeping physical coordinates changes which inverse problem is solvable; here there is also a specific indistinguishability witness for each omitted read. This is a CRT phase calculation, not a prime-window occurrence.

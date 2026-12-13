# The full sparse-probe ladder at widths 2^a−1

Use the [marked all-width inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/37d2053dff357de76e1c29bc5491c8eb5ec07354/abstract-concepts/gilbreath-four-vertex-all-width-contact-inverse.md) and the [two/three contact density calculation](https://github.com/eliottcassidy2000/math/blob/d813088267dd7011ade25dd1084348092227c4ed/research/gilbreath_sparse_contact_two_three_probe_density_20261213.md). The new step uses inverse images of *two omitted wall flags*, followed by decomposition into time residues. This is the precise raw-flag model after a cap-two restart, not a sparse model asserted for actual primes, and not pair-XOR querying.

Let R=2^a, r=R−1, n the number of aligned wall slots, and k≥1 the maximum number of eligible contacts. Denote by q(n) the minimum worst-case number of raw flag probes needed to decide whether the input is identically zero. For 1≤k<R write L=1+floor(k/2). Then

    n − ceil(n/L) ≤ q(n) ≤ n − ceil(max(0,n−R+1)/L).

In particular the sharp asymptotic density is 1−1/L. For k≥R every flag must be read, so q(n)=n. At width 7 this gives density 1/2 for k=2,3, density 2/3 for k=4,5, density 3/4 for k=6,7, and density 1 from k=8 onward. The exact one-contact constant for long blocks is separately given by the [single-launch read bank](https://github.com/eliottcassidy2000/abstract-structures/commit/a8eea4c85e2cbf3553d3dc29a2801da65cc3fed2).

## Why omissions must separate

In aligned coordinates the inverse is X=A(z)Y modulo z^n, where A(z)=(1+z)^r=1+z+…+z^(R−1) over F₂. A one-flag output has at most R contacts in its inverse (including truncation), proving the full read requirement at k≥R. More generally for an arbitrary width r this full read requirement already holds as soon as k≥2^popcount(r).

For k<R, consider the no-contact decision path of any correct detector, even adaptive. If it omits two flags at distance d<L, the hypothetical output with ones exactly at those times is inconsistent with zero but has the same entire probe transcript. Its inverse is the XOR of two length-R consecutive intervals shifted by d. The overlaps cancel, leaving at most 2d≤k contacts after truncation. Thus omitted flags are separated by at least L and there are at most ceil(n/L) of them.

## Why regular omissions attain the density

Omit the multiples of L in [0,n−R], and read everything else. A nonzero invisible output is then Y(z)=F(z^L) with F nonzero; its full inverse polynomial AY has degree at most n−1, so no truncation is needed. Split A by exponents modulo L, writing

    A(z)= Σ_(j=0)^(L−1) z^j A_j(z^L),
    A_j(u)=1+u+…+u^floor((R−1−j)/L).

Since 2L≤R, every A_j has positive degree and constant coefficient 1. For any nonzero F, the product A_j F has distinct smallest and largest nonzero exponents, hence at least two terms. Different j cannot cancel each other. Thus the invisible output requires at least 2L>k contacts. This proves the upper bound with only a bounded terminal guard. It is important that an omission was spaced in *time*, not just assigned a label in an unrooted four-vertex board.

This closes the four-contact density at r=7 (and all r=2^a−1 with a≥3) that the general 2/(|S|+1) lower bound suggested. It also explains the r=9 contrast: although there is a sharp 1/8 density for two or three contacts, four already force **all** reads since (1+z)^9 has only four terms. The two width families need different integer budgets even in the same parity model.

Replay: for R=2,4,8,16,32, sizes R−1,R,2R+3,3R+4 and each k<R, check every nonempty subset of the first at most 14 proposed omitted flags by shifting and XORing the complete R-bit inverse mask. Every result has weight >k (341,351 checks on 228 schedules). Separately check all pairs of candidate omitted flags of distance <L for the truncated inverse's weight bound (56,420 checks).

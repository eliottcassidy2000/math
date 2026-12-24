# Signed cyclic clock: exact sparse defect Green kernel and repair-run pricing

2026-12-24. For the [signed-response sharp Fourier drop](https://github.com/eliottcassidy2000/each-problem/commit/2d7515d57fbdb29f81058ab50dd1d00a04fb2e98), let t_i in {-1,1} be a cyclic mixed word of length k, r its number of cyclic one-runs, and Delta=K/b. Use the source's unitary Fourier transform and multiplier f(c)=(2-c)/(5-4c)-c, so 4 Delta=sum_m f(c_m)|hat t_m|². All indices are cyclic.

## 1. Price the actual occupied two-step defects

Set a_i=(t_i-t_(i+2))/2 and d_2=|supp a|. Subtract the source's entire run-count bound instead of just the top alternating eigenvalue. Exact algebra gives

    4/3 - f(c) - (2/3)(1+c)
      = (4/3)(1-c²)/(5-4c).

Since |hat a_m|²=(1-c_m²)|hat t_m|² and 2r/3=k/3-(k+R_1)/6, the precise gap is

    G=2r/3-K/b
     =(1/3)sum_m |hat a_m|²/(5-4cos(2pi m/k)).

In particular

    d_2/27 <= G <= d_2/3.

The resolvent 1/(5-4 cos theta) has Fourier coefficients (1/3)2^(-|j|), obtained by summing the two geometric series. On the cycle this yields the exact sparse support ledger

    G=(1/9)sum_{i,j in supp a} a_i a_j H_k(i-j),
    H_k(v)=sum_{ell in Z} 2^(-|v+ell k|).

For 0<=v<k, H_k(v)=(2^(-v)+2^(-(k-v)))/(1-2^(-k)). Every entry is rational. This is a positive definite Green kernel on signed two-step defects, not a count of all bit patterns.

## 2. The natural defect atoms are repeat runs

Let c_i=1[t_i=t_(i+1)]. Then a_i is nonzero iff c_i != c_(i+1). Each maximal run of ones in c (length ell) beginning at j contributes precisely two defects, at j-1 and j+ell-1, with opposite signs. Indeed the word is constant on the repeated edges and flips on both adjoining edges. Thus the support is a bank of directed dipoles. Their individual self-energy is

    (2/9)(H_k(0)-H_k(ell))
     = (2/9)(1-2^(-ell))(1-2^(-(k-ell)))/(1-2^(-k)).

The exact remaining interaction is the signed four-term finite difference of H_k at every pair of dipoles. Therefore the gap distinguishes long repeat runs from isolated duplicated bits and keeps their relative positions, not just the run count.

For example suppose every alternating gap between successive repeat runs contains at least D zero c-edges, and there are R repeat runs. Distinct-run defect endpoints are at cyclic distance at least D (all intra-run endpoints remain separate terms). In each direction from any endpoint i, other-run endpoints are distinct integers at distances >=D; hence the absolute sum of their periodized weights is <=2*sum_(d>=D)2^-d=2^(2-D). The total cross energy is at most (2R/9)2^(2-D). Consequently

    |G - sum_runs (2/9)(H_k(0)-H_k(ell))| <= (8R/9)2^(-D).

The bound includes cyclic wraparound through the periodized kernel. If R=1 no cross terms occur. When isolated duplicated bits are far apart, each spends asymptotically 1/9 of the normalized drop beyond the run-count tariff. A long well-separated repeat run instead spends up to 2/9 regardless of its length. These statements concern the run-count gap, not the total gap from k/3, which also charges every repeated edge by 1/3.

## 3. Replay and connections

For every mixed cyclic binary word k<=12, compare the exact rational autocorrelation formula with the dipole kernel. Let L=2^k-1, R_j=sum t_i t_(i+j). Then

    36 L G = 24 L r - 9 (sum_(j=0)^(k-1) 2^(k-1-j) R_j - L R_1)
           = 4 sum_(i,j) a_i a_j (2^(k-v)+2^v), v=(i-j) mod k.

This identity uses no floating roots and is checked by the replay below. The exact exhaustive replay passed 8,166 mixed words. It is also a literal finite resolvent inversion.

Archive links: [signed response 2-adic structure](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/signed_response_2adic_structure_20261105/PROOF.md), [Jordan drift](https://github.com/eliottcassidy2000/math/commit/b87ec23f8899d1a6231d95c6089892c83d58c8eb), [marked physical source fences](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/2026-12-24-retained-lift-gates-and-physical-source-fences.md), and [rounded drift primitive fourth-root obstruction](https://github.com/eliottcassidy2000/math/commit/06b7dbf1f1b54dc81692b59f843e31d52da62bb8). The signed cyclic clock admits a positive sparse kernel, while the rounded drift controller has a nonzero next Fourier layer at every depth. The former does not give a finite corrector or physical Collatz descent for the latter.

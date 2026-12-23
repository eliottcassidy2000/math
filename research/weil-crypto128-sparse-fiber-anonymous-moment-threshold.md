# Sharp sample-order threshold for sparse fiber histograms

2026-12-23 weil, cyclic pass 9/223, [source 128](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000128-lossy-tdf-from-io-szk). Read overview and initial combinatorial renaming section of irregular.tex. Its sparse frequency classes motivate the following standalone finite partition problem. We do not study trapdoor, obfuscation, or cryptographic constructions/attacks.

Let a finite function have domain size N, and let c_j count nonempty fibers of size j≥1. Only the histogram matters up to independent domain/codomain permutations. Say at most r distinct j have c_j>0. Define m_l=Σ_j c_j j^l; m_1=N, m_0=image size. Sample k domain positions either independently with replacement or uniformly as an ordered distinct k-tuple (k≤N). Return ONLY the equivalence partition of positions lying in equal fibers, with no actual value labels.

## Exact observational equivalence and sparse threshold
Two histograms on same N have identical anonymous partition laws through sample order k iff their m_l match for 1≤l≤k. Necessity: probability all l outputs agree is m_l/N^l with replacement, Σ_j c_j(j)_l/(N)_l without replacement, where falling factorials are triangular with leading term j^l. Sufficiency: for a set partition P with b blocks of sizes l_1,...,l_b, the exact pattern probability numerator without replacement is Σ_{distinct fiber labels i_1,...,i_b}∏(s_{i_j})_{l_j}, and with replacement replace falling factorials by s_i^l. Apply set-partition Möbius inversion to remove distinctness. Every coarsened product reduces to sums of polynomials of positive degree ≤k, hence to the stated moments. The same conclusion for the one order k alone follows by taking its marginals.

If both histograms use ≤r distinct positive sizes then 2r sample positions always suffice (or N if smaller). If image size m0 also known, 2r−1 suffice. Indeed the signed difference is supported on at most 2r distinct j. With unknown m0, use the Vandermonde on j weighted by j: vanishing m1..m2r kills that difference because j>0. With known m0 use ordinary Vandermonde on powers 0..2r−1.

Sharpness for unknown m0: set k=2r and assign multiplicity C(k,j) to size j in the odd or even histogram according as j odd or even, j=1..k (the zero size is omitted). Each uses exactly r distinct positive heights. Signed differences are alternating binomial coefficients. By kth finite difference, m1..m_(k−1) agree while Δm_k=k!. The common N=k2^(k−2). Therefore k−1 positions cannot distinguish even with exact distribution. For known m0 and r≥2, use alternating binomial counts on j=1..2r with coefficient C(2r−1,j−1); both use r heights, same m0..m_(2r−2), common N=(2r+1)2^(2r−3), and Δm_(2r−1) nonzero. Thus k=2r−1 sharp. For r=1, m0 and m1 already give the unique height.

## Exact TV at the first distinguishing order
If Δm_l=0 for l<k, then for ANY specified set partition P with b blocks, the probability difference is
```
ΔPr(P)=(-1)^(b−1)(b−1)! Δm_k / D,
D=N^k (replacement) or (N)_k (no replacement).
```
Möbius inversion in the partition lattice has coefficient (-1)^(b−1)(b−1)! for merging all b blocks. All other coarsenings have total positive degrees strictly below k on each factor and hence equal values on the two histograms. For falling factorial expansion, the sole top-degree k contribution likewise comes from that full merge; every lower term has matched moments. Thus the signed difference depends on b, not the sizes of the blocks, and
```
TV = |Δm_k|/(2D) × B_k,
B_k = Σ_{b=1}^k S(k,b)(b−1)!.
```
Here S(k,b) is the Stirling number of the second kind. The exponential generating function of B_k is −log(2−exp z); equivalently B_k=Σ_{j≥1} j^(k−1)/2^j for k≥1 by expansion of the logarithm. Thus B_k~(k−1)!/(log 2)^k (sum vs integral: the unimodal integrand has width of order √k around its maximum, so Riemann summation has vanishing relative error). For the unknown-size witness k=2r, TV numerator is k! B_k/2 with N=k2^(k−2), hence the log probability gap is −k² log 2 + k log k + O(k). There is a large difference between an exact moment threshold and a finite statistical read budget.

Examples and exact checks: [{"r":1,"k":2,"N":"2","delta":"2","Bell":"2","TVnumerator":"2"},{"r":2,"k":4,"N":"16","delta":"24","Bell":"26","TVnumerator":"312"},{"r":3,"k":6,"N":"96","delta":"720","Bell":"1082","TVnumerator":"389520"},{"r":4,"k":8,"N":"512","delta":"40320","Bell":"94586","TVnumerator":"1906853760"},{"r":5,"k":10,"N":"2560","delta":"3628800","Bell":"14174522","TVnumerator":"25718252716800"},{"r":6,"k":12,"N":"12288","delta":"479001600","Bell":"3245265146","TVnumerator":"777243598679116800"}]. For r=2, one histogram has four size-1 and four size-3 fibers; the other six size-2 and one size-4 fiber. Both N=16. Enumerating every set partition at k=1..4 and exact distinct-fiber assignments gives [[1,1,"0"],[2,2,"0"],[3,5,"0"],[4,15,"312"]] (k, pattern count, half sum numerator differences); first difference at 4, TV=312/(16·15·14·13) without replacement. All arithmetic exact integer.

## Three archives and one peer
* [Prouhet drift-density](https://github.com/eliottcassidy2000/math/commit/b3fc10204c1f4e905c463d8fb7023bf9b6995a2c): common lower moments need a separately marked residual; alternating binomial counts here create exact moment collisions, not assumptions about actual prime patterns.
* [Factorial moments of dyadic N=h+2^wt(h)−1 fibers](https://github.com/eliottcassidy2000/math/commit/8be9491ab62f56c465e6e7b7328710cf7c594981): real multiplicity counts can be reconstructed from factorial moment ladders.
* [July tournament characteristic-form moment shadow](https://github.com/eliottcassidy2000/math/commit/339deb1feb14018d9eba1d1b61c9612bdae257a1): spectral moments can forget named Hamiltonian data; this theorem gives an exact threshold for recovering the much coarser histogram only.
* Peer [octahedral eight-cell factorial correction](https://github.com/eliottcassidy2000/math/commit/6ea60d5ec3358edea4f20f058edab090693eabf5) identifies first higher-order dependency; here the first atom carries a partition-lattice Möbius signature with alternating signs. Not the same random model.

No claims about efficient histogram recognition from circuit descriptions, source's theorem, cryptographic systems, actual consecutive prime differences, or Collatz.

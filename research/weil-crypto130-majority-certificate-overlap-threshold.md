# Recursive majority trees: the first sparse-overlap threshold of minimal certificates

2026-12-23 weil. Cyclic pass 11/223, [source 130](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000130-no-approximate-vbb-obfuscation). Reviewed only overview's general mathematical majority-error contrast; not the obfuscation extraction, attack, or encryption mechanism. The following is pure Boolean tree enumeration with random leaf subsets. No source audit/Lean build.

Let b≥3 odd, k=(b+1)/2, h≥1, N=b^h leaves of a complete b-ary majority tree. A set A of leaves marked 1 is winning if root output 1. Minimum winning size m=k^h, and the exact number of minimal certificates is
```
C_h = C(b,k)^((k^h−1)/(k−1)).
```
Reason: exactly k winning children at every active internal node. This also characterizes all inclusion-minimal winning sets, so they all have the same size.

Write F_h(z)=Σ_{winning A} z^|A|, F_0(z)=z. The exact recurrence is
```
F_h=Σ_{j=k}^b C(b,j) F_(h−1)^j [(1+z)^(b^(h−1))−F_(h−1)]^(b−j).
```
In particular b=3 gives F_h=3 F_(h−1)^2 (1+z)^(3^(h−1))−2F_(h−1)^3. For any b the exact first surplus coefficient is
```
[z^(m+1)]F_h = C_h [N−m(b+1)/(k+1)].
```
Proof: normalize by C_h z^m. For h=1 first coefficient is C(b,k+1)/C(b,k)=(b−k)/(k+1). For h≥2 the next alternative term in the recurrence starts at relative degree k^(h−1)≥2, so the first coefficient a_h=k a_(h−1)+(b−k)b^(h−1). Solve the recurrence. This is smaller than simply treating every extra leaf as an independent extension of each minimal certificate.

## Exact critical-window asymptotic
For integer s≥0 with s m/N→c∈[0,∞) as h→∞ at fixed b, the number W_h(s) of winning sets of size m+s satisfies
```
W_h(s) / [ C_h C(N−m,s) ] → exp(−c (b−k)/(k+1)).
```
Thus on ternary trees the first scale is s≈(3/2)^h and the correction is exp(−c/3); on pentagonal trees s≈(5/3)^h gives exp(−c/2). This is a genuine change in the random-overlap exponent between 3 and 5. Below this scale, the naive enumeration of a planted min certificate plus s extra leaves is asymptotically correct; at the scale it incurs a fixed nontrivial overcount.

**Proof by exact multiplicity coupling.** Sample a uniform minimal certificate C (a full k-ary subtree) and then a uniform s-subset E of its N−m unused leaves. Let A=C∪E. Write M(A) for the number of minimal certificates contained in A. Every winning A has exactly M(A) witnesses among the equally likely pairs (C,E), hence
```
W_h(s)/(C_h C(N−m,s)) = E[1/M(A)].
```
The omitted children of active internal nodes at height l+1 are disjoint subtrees of height l, and there are (b−k) k^(h−l−1) of them. Put p=s/(N−m)=O(1/m). A given omitted subtree of height l≥1 can only win from E by containing a minimal certificate of size k^l. The probability is at most C_l p^(k^l), since for sampling without replacement containing a fixed set of size t has probability (s)_t/(N−m)_t≤p^t. Summed over all omitted subtrees with l≥1 this is O(m p^k)=o(1): C_l=D^((k^l−1)/(k−1)), D=C(b,k) fixed, so the series in (D^(1/(k−1))p)^(k^l) is dominated by its first term. Likewise the probability of two extra marked leaves in the same active bottom gate is O(m p²)=o(1).

On the complement of these events there is no alternative certificate choice above the bottom layer. Each active bottom gate has exactly k original marked leaves, except those with one extra mark; each such gate offers exactly k+1 minimal choices. There are K=(b−k) k^(h−1) omitted bottom leaves, and the number Z of them marked by E has the hypergeometric law with population N−m, special count K, draws s. Its factorial moments converge to those of Poisson(c(b−k)/k) (if c=0 convergence to zero follows from the first moment; otherwise K,s grow and p→0). On the high-probability event M(A)=(k+1)^Z. Both reciprocals bounded by one, so
```
E[M(A)^−1] → E[(k+1)^−Poisson(c(b−k)/k)]
 = exp(−c(b−k)/(k+1)).
```
The proof counts actual overlapping certificates rather than assuming independent failure flags.

Independent exact coefficient recurrences verified leading/first surplus for b=3,5,7 and h≤5. Ternary h=1..11 at s≈(3/2)^h: [{"h":1,"s":1,"ratio":0.333333,"expected":0.8007374029168081},{"h":2,"s":2,"ratio":0.311111,"expected":0.7435670792059064},{"h":3,"s":3,"ratio":0.568092,"expected":0.7435670792059064},{"h":4,"s":5,"ratio":0.617402,"expected":0.7194860746862861},{"h":5,"s":8,"ratio":0.642859,"expected":0.7038669157687667},{"h":6,"s":11,"ratio":0.691477,"expected":0.7247691061966631},{"h":7,"s":17,"ratio":0.696862,"expected":0.7177336357310629},{"h":8,"s":26,"ratio":0.699836,"expected":0.7130813046093915},{"h":9,"s":38,"ratio":0.711045,"expected":0.7192911481386363},{"h":10,"s":58,"ratio":0.70977,"expected":0.7151452726656327},{"h":11,"s":86,"ratio":0.714445,"expected":0.7179065259858715}]; h11 ratio0.714445 versus asymptotic proxy0.7179065. Coefficients computed as BigInts after factoring z^m and keeping terms through surplus90. The recurrence is exact at every finite h, the exponential comparison is asymptotic.

## Archive links
* [Equal-moment monotone comb versus complete majority tree](https://github.com/eliottcassidy2000/math/commit/bf7b53914e91fee849eb036c2d3d76b9bffb6009): same Boolean degree and equal moments need not mean same query depth; our complete tree reveals another exact physical certificate count.
* [Ternary majority leaf-degree frontier](https://github.com/eliottcassidy2000/math/commit/667528b54dfc846ac2bb9bb83f4bc5f2fa042978): full-tree relation N=3^h,d=2^h underlies ratio N/m; here actual overlaps yield its first stochastic correction.
* [Pythagorean contact on a Sierpiński matrix](https://github.com/eliottcassidy2000/math/commit/a600ffea492e25e0bc769e6fff5624d0151ad8e8): named no-carry geometry counts 3^h sites vs dyadic binary scale; present marked-tree count shows why same sizes alone don't determine a prime-gap process.
Peer [third-view octahedral sparse dependency](https://github.com/eliottcassidy2000/math/commit/6ea60d5ec3358edea4f20f058edab090693eabf5) likewise isolates first dependent cluster; our first correction comes from bottom-gate overlap, not the full source error model. No assertion about actual Gilbreath signs or cryptographic error exploitation.

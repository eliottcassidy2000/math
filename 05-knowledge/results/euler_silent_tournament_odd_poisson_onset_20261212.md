# Poisson onset for odd silent tournament edits

The [linear rare-carrier law](https://github.com/eliottcassidy2000/math/commit/7c65b609a5d3be3a12924c48851d9bb7e8ed6273) and [typical-scale abundance](https://github.com/eliottcassidy2000/math/commit/01c7c5f1b01b808862896e67ae8d35986a0ff4d0) leave a moderate-deviation boundary. For a uniform n-vertex tournament and an odd edit target k, define
```
c_n = (k-(n-1))²/n - 3 log n .
```
If c_n tends to a finite real c, on either side of the center n−1, the number of silent k-masks converges to Poisson with mean exp(-c/2)/sqrt(2*pi). In particular the existence probability tends to 1-exp(-exp(-c/2)/sqrt(2*pi)), and the typical onset lies at distance sqrt(3n log n), not O(sqrt(n)). For finitely many distinct odd targets, each satisfying the same hypothesis with possibly different constants or sides, the counts converge jointly to independent Poisson variables.

## Single transposition and other carriers

A pair e has transposition edit count K_e=1+2 Bin(n−2,1/2), with mean n−1. For a target in the stated window, Stirling gives
```
Pr(K_e=k) = sqrt(2/(pi*n)) exp(-(k-(n-1))²/(2n)) (1+o(1)).
```
Thus the expected count over unordered pairs has the stated limit.

Nontransposition odd carriers are absent with exponentially high probability. Use the comparison-orbit generating function from the linear lower-tail note at a fixed z<1 sufficiently close to one. For any bounded support s>=3 the outside factors are at most f2(z)^(s/2) per vertex, with f2=(1+z²)/2. The Chernoff factor contributes z^(-k), with k/n=1+o(1). Because the logarithmic derivative of f2 at z=1 is one, f2(z)^(3/2)/z<1 for such z. The global moved-pair bound handles larger supports uniformly; at most n^s permutations cannot offset the exponential-in-sn bound. This works on both sides of the transposition mean.

## Factorial moments: the missing comparison is a whole cut code

Fix l distinct support pairs whose union V has size at most 2l. For each outside vertex, record the vector of mismatch signs on the l pairs. It is induced by the independent fair arrow bits on V: every entry is fair and any two distinct entries are independent, even if edges overlap. Vectors at distinct outside vertices are independent. If the l pairs are disjoint their whole row is independent, and after conditioning on the arrows inside V the target binomial counts differ by at most O_l(1) from the unconditioned targets. Such shifts change each moderate-deviation point probability by a factor 1+o(1), uniformly in the inside arrows. Thus disjoint support tuples contribute the product of the limiting means to every fixed (mixed) factorial moment.

For any overlapping tuple, convert the row entries into signs in {+1,-1}; their mean is zero and covariance is the identity. Uniformly over the finitely many overlap shapes for fixed l, the log moment-generating function of a row at vector theta is ||theta||²/2+O_l(||theta||³). Each required sum of raw mismatch signs is ±sqrt(3n log n)+O_l(sqrt(n/log n)), after any internal O_l(1) shift. Tilt by the signed target vector divided by n. The cubic remainder across n rows is o(1). Chernoff then bounds the joint exact event by n^(-3l/2+o(1)). To get the full exponent, retain the tilted lattice point bound n^(-l/2): the row-law support spans R^l because its covariance is identity. Its characteristic function has modulus one only at finitely many points on the l-torus (differences span a full-rank integer lattice). Near each such point the modulus is at most exp(-c_l||u||²), uniformly for theta->0; elsewhere it is bounded below one. Fourier inversion gives the stated n^(-l/2) bound for n independent tilted rows. Thus overlap costs n^(-2l+o(1)), and all overlapping tuples have only O_l(n^(2l−1)) labelings. They vanish from every factorial moment. For distinct requested edit counts, the same pair cannot realize two different targets; those repeated-support terms vanish identically.

The factorial-moment criterion yields the Poisson law. Taking l=2 also excludes intersecting support pairs with probability tending to one. Different disjoint transpositions cannot give the same flip mask: if they did, their product would be a nontrivial involutive tournament automorphism, impossible because its transposed pair would have its own arrow reversed. Hence these are genuine mask counts, not just witness counts.

This proof uses pairwise independence only to set the quadratic rate, not as a replacement for the jointly supported cut code; the latter is retained in the lattice Fourier estimate.

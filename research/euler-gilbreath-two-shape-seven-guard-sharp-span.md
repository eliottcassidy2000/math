# Two independent gap parameters give sharp \(R(\log R)^{7/3}\) span

For integers \(a>d>0\) the gap words
\[
 (a,a+2d,a-d,a+d,a),\qquad(a,a+2d,a+d,a-d,a)
\]
have first folds \((2d,3d,2d,d)\) and \((2d,d,2d,d)\), and common second fold \((d,d,d)\). The endpoints at depths zero and one agree, so the switch works in every common exterior. Its full union is the translate of the seven offsets
\[
 0,\ a,\ 2a+2d,\ 3a+d,\ 3a+3d,\ 4a+2d,\ 5a+2d.
\]
In the disjoint-interval class with independently chosen \(a,d\) at each placement, the sharp full-union admissible span is \(\Theta(R(\log R)^{7/3})\). This improves on the [one-scale exponent \(7/2\)](https://github.com/eliottcassidy2000/math/commit/f7697433e2f555bf623d4e89dc75c9f5019599a6). It does not assert optimality over other families or consecutive-prime realization.

**Upper bound.** Use the same random common omitted residues as in the one-scale proof, and blocks of length \(L\asymp(\log R)^{7/3}\). Choose the start in the first quarter, \(2\le a\le L/20\), and \(1\le d<a\). Each block contains \(\asymp L^3\) distinct placements: the initial two sorted sites recover the start and \(a\), and the next recovers \(d\). Each survives with probability \(\gg(\log R)^{-7}\), so the expected number is bounded below. The second moment is bounded as follows. The seven coefficient points in the \((a,d)\) plane are
\[
 (0,0),(1,0),(2,2),(3,1),(3,3),(4,2),(5,2).
\]
No line contains more than three: this is checked by taking each of the 21 pairs and testing all seven points with the two-by-two determinant. If two placements share \(j\) sites, the rank of the matching equations is at least the rank on the first placement's three parameters alone. Thus rank is at least 1 for \(j=1\), 2 for \(j=2,3\), and 3 for \(4\le j\le6\). There are at most \(O(L^{6-\mathrm{rank}})\) pairs for each matching pattern. Ignore primes up to \(O(L)\) for these pairs; at larger primes the \(14-j\) sites are distinct. Their total second-moment contribution is at most
\[
 O\!\left(L^{6-\mathrm{rank}}
       \big(\log L/\log R\big)^{14-j}\right)=o(1),
\]
since \((7/3)(6-\mathrm{rank})<14-j\) for all the listed cases. The diagonal has \(O(L^3)\) choices and costs \(O(1)\); the disjoint pairs have \(O(L^6)\) choices and cost \(O(1)\). In those two cases use the collision-factor moment estimate from the one-scale proof: every nonzero site difference is a fixed linear form with \(O(L^{k-1})\) tuples per value in \(k=3\) or \(6\) parameters, hence the product of its Euler corrections has bounded average by Hölder. Cauchy–Schwarz, followed by linearity over \(C R\) separated blocks, yields \(R\) successful copies for one common set of holes. A fixed dilation handles the finitely many small primes, and primes above \(7R\) cannot be covered.

**Lower bound.** In span \(H\), at least half the disjoint intervals have width \(O(H/R)\), so \(a,d\le D=O(H/R)\). With those two parameters fixed, the upper sieve on starts gives \(O(HG(a,d)/(\log H)^7+H^{1/2})\), with \(G\) the product of \(1+O(1/p)\) over primes dividing the nonzero differences of the seven offsets. Indeed outside those primes exactly seven classes are forbidden; this is the same uniform sieve with exceptional factors as in the linked one-scale proof. Each difference is a nonzero fixed linear form in the two parameters and takes each nonzero value \(O(D)\) times. The same bounded Euler-product moments and Hölder give \(\sum_{1\le d<a\le D}G(a,d)=O(D^2)\). Summing the upper sieve gives \(R\ll HD^2/(\log H)^7\); inserting \(D=O(H/R)\) proves the lower bound.

The extra degree of freedom here is a genuine shape ratio \(a/d\), not merely relocating a fixed scaled guard. The determinants control whether several common physical sites really impose distinct constraints.

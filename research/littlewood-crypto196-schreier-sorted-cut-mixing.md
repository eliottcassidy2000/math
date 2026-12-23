# 196: A factor-two improvement of the initial Schreier trace exponent

Source [symmetric group diameter, diameter.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000196-symmetric-group-diameter/tex/diameter.tex), trace and levels reread as well (full mathematical sections read during earlier pass). The source's bootstrap begins with a uniform directed Schreier walk on N=(n)_t ordered tuples, with a generating set S containing identity, k=|S|. Its initial mixing proof uses a norm gap at least 1/(k^2 N^3) and time k^2 n^(4t). Here is a strictly stronger elementary bound at that same step. No new asymptotic diameter class is claimed.

## Ordered-value chain comparison

Let f be real, sum zero, norm one on the N states. Order its values f_1<=...<=f_N and set delta_i=f_(i+1)-f_i. For each i, at least one generator arc crosses the cut of the first i states, since the directed graph is strongly connected. In fact at least two arcs (one each way): the permutations preserve the size of the cut, so total outgoing crossings equal total incoming crossings. For any arc x->y, (f(x)-f(y))^2 is at least the sum of delta_i^2 over the cuts it crosses, because all consecutive differences are nonnegative. Therefore

sum_{s in S} ||f-rho(s)f||² >= 2 sum_{i=1}^{N-1} delta_i².

The path graph on N vertices has gap 2-2cos(pi/N), by direct cosine eigenvectors, so this is at least 4(1-cos(pi/N)). For complex f apply to real and imaginary parts separately.

For P=k^-1 sum rho(s), the identity pair terms in the exact variance formula

1-||Pf||² = (1/(2k²)) sum_{s,s'} ||rho(s)f-rho(s')f||²

already supply all the preceding generator differences with coefficient 1/k². Thus on mean-zero vectors

||P||² <= 1 - 4(1-cos(pi/N))/k².

(The case N=1 is trivial.) Consequently

a_t(mu^{*M}) <= 1+(N-1)(1-g)^M,
g=4(1-cos(pi/N))/k².

Take M=ceil(log(N-1)/g), or max(1,M) for the tiny N=2 case. This gives a_t<=2. Since g~2pi²/(k²N²), the new initial cost is O(k² N² log N), or n^(2t+O(1)) for the source's choice k<=n²,t=O(log²n/log log n). The source's remaining bootstrap r=n^{O(log log n)} is unchanged. For the displayed t=ceil(10^6 log² n/log log n), the original explicit initial exponent 4t+4 becomes 2t+O(1), up to the logarithm and integer rounding. This is an improvement of a constant in that proof, not a different order of growth for the full diameter.

## Weighted version and sharp order

For any probability weights w_s with w_identity>0, every nontrivial cut has a crossing in both directions of weight at least min_{s!=id} w_s. The same sorted proof gives the norm-square gap >=4 w_identity min_{s!=id} w_s (1-cos(pi/N)). No symmetry of the directed walk is needed.

The N^-2 order cannot improve universally: for S={id, cyclic N-shift}, the exact norm-square gap is sin²(pi/N), of this order. At k=2 the comparison lower bound is 1-cos(pi/N), so the actual gap is (1+cos(pi/N)) times the comparison lower bound. The proof uses all cuts, whereas the source's single long path argument buys only one extreme difference. Sorting the values is the exact staircase transformation, preserving their variance but lowering the comparison Dirichlet energy.

Three roots: [March odd-hook staircase](https://github.com/eliottcassidy2000/math/commit/a68b3b5a78a80fc1338c0b4b030b82a4a967eecd), [Petersen endpoint affine relations](https://github.com/eliottcassidy2000/math/blob/main/research/petersen-endpoint-short-affine-relations-two-three.md), [Landau slack](https://github.com/eliottcassidy2000/math/commit/6dffffd5a4b8b9c75a34762c273d94053e8de721). Peer Cauchy's fourth tuple moment sees layer order (b89ddd3de83e68c663ef82bf68a5b05064fad3a2); the sorted cut comparison instead prices initial trace decay independent of that order, so it cannot recover the named hierarchy.

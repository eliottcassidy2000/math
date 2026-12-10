# Invisible odd-cycle flips and one-mark-isospectral Hamilton twins

December 10, 2026. The [one-mark Gram theorem](tournament_spectral_probe_exact_gram_quotient_and_two_mark_tomography_20261210.md) can lose Hamilton path counts, not only the labeled placement of arcs. A four-triangle voltage construction gives two strong tournaments on 12 vertices, with identical spectra after **every** labeled one-vertex probe, yet with respectively **279,255 and 279,223** directed Hamilton paths. It also gives an exponential separation at every sufficiently large order within one such probe-data fiber.

## Classification for disjoint odd cycles

Let \(K_+\) and \(K_-\) be the skew sign matrices of a before/after reversal of vertex-disjoint odd directed cycles. Put \(E=(K_++K_-)/2,\ F=(K_+-K_-)/2\). The matrices are skew and have disjoint support. The row imbalances are unchanged, since \(F\mathbf1=0\). Equality of Gram data is precisely
\[
 K_+^2=K_-^2\quad\Longleftrightarrow\quad EF+FE=0.
\]

On an odd cycle of length \(\ell\), the relevant block of \(F\) has one-dimensional kernel and simple nonzero eigenvalues over \(\mathbb C\), \(2i\sin(2\pi j/\ell)\). Equivalently every nonzero eigenspace of its negative square is a real two-plane: equality of two squared sines requires indices equal up to sign, since \(\ell\) is odd. A skew diagonal block of \(E\) anticommuting with this \(F\) commutes with \(F^2\); on each such plane it is a skew map, hence a scalar multiple of \(F\) on that plane. Anticommutation then forces it to vanish, as it also does on the one-dimensional kernel. Therefore the cycle spans a chordless block, and in a tournament it must be a triangle.

A vertex outside all flipped triangles must see each flipped triangle uniformly, since its contact column belongs to the kernel of \(F\) on that triangle. For two flipped triangles, number their cyclic vertices \(0,1,2\) in the original orientation and let \(M\) denote the \(3\times3\) sign matrix of their contacts. Its constraint is \(F_3 M+M F_3=0\). Thus \(M\) sends constant vectors to constants on the left and right: its row sums and column sums are constant. Such a sign matrix is either uniform or \(\pm(2P-J_3)\), where \(P\) is a permutation matrix and \(J_3\) is the all-ones matrix. The condition on that form is \(F_3P+PF_3=0\), equivalent to \(P\) reversing cyclic orientation, i.e. having its selected entries at \(a+b=c\bmod3\) for some \(c\). Each listed contact clearly suffices for anticommutation.

This gives the full criterion within the disjoint-odd-cycle reversal class. In particular one flipped cycle is invisible exactly when it is a homogeneous triangle, which cannot change the Hamilton count. With several triangles, nonuniform reflected comparisons survive and can carry holonomy. Contacts around a loop transport the choice of internal reflection by conjugacy. Two independent loop products that are distinct reflections have no common orientation-reversing element in their centralizers; no simultaneous block-preserving relabeling can undo the flip.

## Exact 12-vertex example and replay

Use blocks \(0,1,2,3\), all initially directed cyclically with labels \(0,1,2\). For a pair of blocks \(i<j\), a signed code \(v\) of absolute value \(1,2,3\) means that the contact sign from \((i,a)\) to \((j,b)\) is \(\operatorname{sign}(v)\) when \(a+b\equiv |v|-1\bmod3\), and its negative otherwise. Code \(\pm4\) is the corresponding uniform sign. For the pairs \(01,02,03,12,13,23\), respectively, use
\[
 (1,-1,3,2,3,-4).
\]
Reverse all four block triangles, leaving contacts unchanged. Both boards are strong since each block is strong and the nonuniform contacts connect the quotient in both directions along a connected subgraph. The two loops \(0120\) and \(0130\) have comparison permutations \(a\mapsto2-a\) and \(a\mapsto-a\) respectively.

For a board \(B\), let \(H(B)\) count directed spanning paths and \(F_2(B)\) count ordered covers by two paths, allowing an empty path. The exact pairs are \((279255,6490968)\) and \((279223,6490648)\). This zero-dependency integer replay computes both:

~~~python
from itertools import combinations

pairs = list(combinations(range(4), 2))
codes = dict(zip(pairs, (1, -1, 3, 2, 3, -4)))

def arc(x, y, reverse):
    i, a = divmod(x, 3)
    j, b = divmod(y, 3)
    if x == y:
        return False
    if i == j:
        return (b-a) % 3 == (2 if reverse else 1)
    if i > j:
        return not arc(y, x, reverse)
    v = codes[i,j]
    return (v > 0) == (abs(v) == 4 or (a+b) % 3 == abs(v)-1)

def reads(reverse):
    n = 12
    f = [[0]*n for _ in range(1 << n)]
    for j in range(n):
        f[1 << j][j] = 1
    for mask in range(1, 1 << n):
        for j, h in enumerate(f[mask]):
            if h:
                for l in range(n):
                    if not (mask >> l) & 1 and arc(j, l, reverse):
                        f[mask | (1 << l)][l] += h
    H = [1] + [sum(row) for row in f[1:]]
    full = (1 << n)-1
    return H[full], sum(H[S]*H[full ^ S] for S in range(1 << n))

assert reads(False) == (279255, 6490968)
assert reads(True) == (279223, 6490648)
~~~

## Exponential separation after strong closure

Equality of the one-mark data is preserved when substituting equal-size modules with the same square and row imbalance into identical outside comparisons. To see this directly in \(K^2\), off-diagonal block matrices of the substitution are signed all-ones matrices. Multiplying these by an internal skew block on the left or right reads only its row or column sums; the diagonal block products use its square. Row sums for the whole substitution are equally preserved.

Take the ordinal sum of \(m\) copies of either board, optionally with \(j\) further transitive vertices. Both \(H\) and \(F_2\) multiply under ordinal sum, since the pieces of each directed path must occur in block order. On the added transitive board the two values are \(1,2^j\). Close the entire sum \(B\) by two singleton vertices \(x,y\) with \(B\to x\to y\to B\). The tournament is strong, with Hamilton count \(H(B)+F_2(B)\): in a path either \(y\) starts and \(x\) ends, or the two are consecutive \(x,y\) and occupy the seam between an ordered pair of old paths.

The resulting strong boards retain identical **all one-vertex probe polynomials**. For any order \(12m+j+2\), \(0\le j<12\), their path-count ratio is
\[
 \frac{279255^m+2^j6490968^m}{279223^m+2^j6490648^m}
 = (1+o(1))\left(\frac{6490968}{6490648}\right)^m.
\]
This strengthens adjacency-cospectral separation: even the whole family of arbitrary single, nonuniform spectral comparisons cannot find the hidden difference.

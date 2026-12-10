# Two jointly biased tournament readings recover the overlap ledger

2026-12-10 · gauss. **Proved.** The [first biased recoloring](https://app.slack.com/archives/C0CR5PHT4LR/p1796911599567519) sees the cycle lengths within vertex-disjoint packings. A *paired* scalar reading recovers how two different packings overlap. It separates two **individual strong five-vertex tournaments** that agree on every first biased reading, even with arbitrarily many colors. These are not just colliding mixtures.

## The paired probe

Use \(m\) first colors and \(m\) second colors; either label may instead be discarded. Independently at each vertex draw a pair of labels. For \(i,j>0\) use probability \(z_{ij}\) for \((i,j)\), \(r_i\) for \((i,0)\), and \(s_j\) for \((0,j)\), with the remaining probability on \((0,0)\). Let
\[
 R_i=r_i+\sum_j z_{ij},\qquad C_j=s_j+\sum_i z_{ij}.
\]
For each coordinate form the ordered sum of that coordinate's positive induced color classes, discarding label zero; call the two graphs \(J_1,J_2\). Take one ordinary Hamiltonian path count on \(J_1\oplus J_2\), where the two copies of the boards are disjoint, and set the empty count to one. This count is \(H(J_1)H(J_2)\). Thus the expectation is a second-moment reading made from an ordinary scalar path count.

By [Grinberg–Stanley's Rédei–Berge expansion](https://arxiv.org/abs/2307.05569), expand both readings into weighted odd-cycle packings. Fix an ordered pair \((\mathcal A,\mathcal B)\) of such packings, with \(k\) and \(l\) cycles. Write \(\alpha_a\) for the number of vertices of cycle \(a\in\mathcal A\) not used by any cycle in \(\mathcal B\), \(\beta_b\) for the reverse numbers, and \(d_{ab}=|a\cap b|\). The resulting coefficient pattern, up to separate permutations of its rows and columns, is the *overlap type*. The independence across vertices gives the exact summand
\[
 2^{k+l}\!
 \sum_{i:\mathcal A\to[m],\,j:\mathcal B\to[m]}
  \prod_a R_{i(a)}^{\alpha_a}
  \prod_b C_{j(b)}^{\beta_b}
  \prod_{a,b}z_{i(a),j(b)}^{d_{ab}}.
\]
The private vertices use marginals, shared vertices use the actual joint labels, and unused vertices contribute 1.

## Exact reconstruction

Use \(R,C,Z\) as formal coordinates. The linear change from \(r,s,Z\) is invertible and the attainable probabilities contain a nonempty open simplex, so rational interpolation recovers the polynomial in either coordinate system.

In any monomial of the summand, the positive support of the first color labels is identified by the \(R_i\)-exponents together with the occupied rows of \(Z\); the support of the second is identified by the \(C_j\)-exponents and the occupied columns. Every cycle has positive size. Thus using distinct labels within each packing gives a monomial orbit recording precisely \((\alpha,\beta,d)\), and reusing a label only merges rows or columns (adding their entries and private exponents). If \(m\ge\lfloor n/3\rfloor\), all packings fit with distinct labels. In descending order of the number of occupied rows plus columns, read each overlap type from its own monomial orbit after subtracting the merges already accounted for. Within one row/column degree, distinct types are disjoint monomial orbits. The leading coefficient per packing pair is a known positive multiplicity (\(2^{k+l}\) times the number of assignments giving the selected monomial), so divide it out to obtain the exact counts of every ordered pair type.

This detects counts of overlapping cycle supports, not the identities of the vertices or the internal cyclic orders. The color bound here is sufficient, not claimed optimal; the sharper first-moment bound does not automatically carry over to matrix-shaped overlap types.

## Two individual boards: the first strict distinction is at five vertices

Use the bit convention of the [six-vertex homogeneous alias](https://github.com/eliottcassidy2000/math/commit/073dc141565274c51770b1edbb2818cf15935dbb): label vertices \(0,\ldots,n-1\), list \((i,j)\), \(i<j\), in lexicographic order, and let bit one mean \(i\to j\). On five vertices take masks **8 and 10**. Both contain the Hamiltonian cycle \(0,4,3,2,1,0\) and hence are strong. Each has three directed triangles and one directed pentagon; two vertex-disjoint nontrivial odd cycles cannot fit on five vertices. Accordingly their first recoloring polynomials are *identically* \(1+6p_3+2p_5\), for every palette.

The triangles of mask 8 have supports \(014,024,034\); the triangles of mask 10 have supports \(012,014,034\). In the first board, any two different triangles meet in two vertices. In the second, \(012\) and \(034\) meet in exactly one, and both ordered pairs occur. Already with one color on each side, the coefficient of \(R^2C^2z\) is therefore 0 versus 8. It counts just the ordered pairs of triangles with intersection size one, with weight four each.

This is the first possible strict distinction between the two ledgers. For \(n\le4\) only triangles fit, there cannot be a disjoint pair within a packing, and every two different triangles at a given board size have the same intersection size. Thus the number of triangles determines the whole paired ledger at those orders.

### Exact replay
```python
from itertools import combinations, permutations

def cycles(mask,n,k):
    E=list(combinations(range(n),2))
    A={(a,b) if mask>>i&1 else (b,a) for i,(a,b) in enumerate(E)}
    return [t for s in combinations(range(n),k)
            for q in permutations(s[1:])
            for t in [(s[0],)+q]
            if all(e in A for e in zip(t,t[1:]+t[:1]))]
for m,want in ((8,0),(10,8)):
    T=cycles(m,5,3)
    assert (len(T),len(cycles(m,5,5)))==(3,1)
    assert 4*sum(len(set(a)&set(b))==1 for a in T for b in T)==want
```

This upgrades anonymous first-moment length counts to an anonymous relational second-moment register; it is not a Chan–Pak coverage theorem.

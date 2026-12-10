# A graph spectrum hears three marks that Fourier power misses

**2026-12-10. PROVED** for the two stated masks and every identical,
nonempty finite rooted graph attached by a bridge at each mark.
**FINITE-EXACT** for the replay with three pendant-path lengths. No
reconstruction of a general mask or LRC(14) row exclusion is claimed.

Take the two cyclic difference sets from the [THM-2802 replay](lrc14_normalized_unit_bispectrum_thm2802.out):
$$S=\{0,1,3,9\},\qquad T=\{1,2,5,7\}\quad\text{in }\mathbb Z/13\mathbb Z.$$
Each has one ordered pair of each nonzero difference: the six unordered
circular distances in both are $1,2,3,4,5,6$. Hence the Fourier powers
agree at every frequency. Compare the related loss in
[THM-2439, cyclic marker replica degree and homometric Gram boundary](../../01-canon/theorems/THM-2439-cyclic-marker-replica-degree-and-homometric-gram-boundary.md).
Here the third interaction is read by a graph rather than a bispectrum.

For a mask $U$ on $C_n$, let
$$D_U(x,t)=\det(xI-A(C_n)+t\,\mathrm{diag}(1_U)),$$
and let $P_0=1$, $P_1=x$, and $P_j=xP_{j-1}-P_{j-2}$ be the path
characteristic polynomials. A nonempty $k$-subset of marks with successive
positive circular gaps $g_1,\ldots,g_k$ contributes
$\prod_iP_{g_i-1}$ to $[t^k]D_U$. Indeed, choosing the $t$ term on those
diagonal entries deletes their rows and columns, leaving a disjoint union
of the intervening paths. For one mark, its single gap is $n$.

Degrees zero and one therefore agree for masks of the same cardinality
on the same cycle. In degree two, the summand at distance $d$ is
$P_{d-1}P_{n-d-1}$, so equal pair autocorrelations force equality of the
entire coefficient polynomial. For the two masks above the cubic gap
triples, sorted inside each triple, are:

| Mask | Sorted triples |
|---|---|
| $S$ | $(1,2,10),(1,4,8),(3,4,6),(2,5,6)$ |
| $T$ | $(1,3,9),(1,5,7),(2,4,7),(2,3,8)$ |

The same recurrence on these triples, and on the full gap tuples
$(1,2,6,4)$ and $(1,3,2,7)$, gives the exact difference
$$D_S(x,t)-D_T(x,t)=2t^3(x^2-1)^2+t^4(x^3-x).$$
For this pair, the first difference is cubic in the mark strength.
The reduction keeps gap-weighted symmetric sums, not the ordered gaps
or an origin. It yields a separator, not a universal decoder.

## Make it an unweighted graph

Let $H$ be any nonempty finite simple rooted graph, with root $v$ and
$h$ vertices. To obtain $G_U(H)$, take a disjoint copy of $H$ at every
mark of $U$ and add just the edge connecting that mark to its copy's
root. Write $q=\chi_H$ and $r=\chi_{H-v}/q$. Block elimination on the
four copies gives
$$\chi_{G_U(H)}(x)=q(x)^4 D_U(x,-r(x))\qquad(U=S,T).$$
The rational identity holds as a polynomial after cancellation. The
cofactor ratio satisfies $r=x^{-1}+O(x^{-2})$ at infinity, with leading
coefficient one for every such $H$. Thus the characteristic-polynomial
difference has leading term $-2x^{4h+1}$: the cubic term gives it, the
quartic term has lower degree, and no choice of the common gadget cancels
it. Since the graphs have $13+4h$ vertices, Newton's identities imply
that their total closed-walk counts agree through length 11, and
$G_S(H)$ has exactly 24 more closed walks of length 12.

For a single leaf, the full polynomial difference is
$-2x^5+5x^3-3x$. If $H$ is any tree, both graphs nevertheless have the
same Ihara zeta function, $(1-u^{13})^{-2}$. A cyclically
nonbacktracking closed walk cannot enter a pendant tree: at a deepest
visited vertex it would have to reverse an edge. Only the two directions
of the base cycle remain. So even the *full* unmarked nonbacktracking
trace sequence misses a distinction that ordinary walks hear at length
12. This is a boundary on the readout, not on using a marked
nonbacktracking operator.

## Algorithmic and historical connections

The [Fourier Transform track of Big O Speedrun](https://bigospeedrun.com/)
suggests separating the cost of a readout from what it retains. At fixed
$x,t$, write $d_i=x+t1_U(i)$. The same determinant is the path continuant
on $(d_0,\ldots,d_{n-1})$, minus the continuant on
$(d_1,\ldots,d_{n-2})$, minus $2$. In the permutation expansion these
are the terms without the wrap edge, the matchings using the wrap edge
(with its negative sign), and the two orientations of the full cycle.
The recurrence $K_j=d_{j-1}K_{j-1}-K_{j-2}$ therefore evaluates the
determinant in $O(n)$ ring operations and constant working ring storage.
This is a structured evaluation bound, not an improvement to general
Fourier transform complexity or a bit-complexity bound.

The older [cycle seam and path leakage](../../session212/cycle-spectrum/PORTS-AND-GOLAY.md)
provides the wildcard analogy: closing a walk and changing the rule for
returns can absorb or expose local attachments. Here the map is literal:
mask $\to$ cycle with rooted gadgets $\to$ two trace sequences. Fourier
power and the unmarked Ihara readout each erase a distinction, for
different reasons. The next hostile test is to look for non-dihedral
pairs with the same entire marked determinant, not just matching
quadratic data. The LRC anchor question is whether a lawful marked
determinant readout exists in that setting; the graph construction does
not supply one.

## Exact replay

Run the following in Python 3. It builds adjacency lists directly and
counts walks by integer propagation, independently of the determinant.

```python
def traces(mask, h):
    n = 13 + 4*h
    adj = [[] for _ in range(n)]
    def edge(a, b):
        adj[a].append(b)
        adj[b].append(a)
    for i in range(13):
        edge(i, (i+1) % 13)
    for j, s in enumerate(mask):
        u = 13+j*h
        edge(s, u)
        for i in range(u+1, u+h):
            edge(i-1, i)
    tr = [0]*13
    for s in range(n):
        v = [int(i == s) for i in range(n)]
        for k in range(13):
            tr[k] += v[s]
            v = [sum(v[j] for j in nbrs) for nbrs in adj]
    return tr

for h in (1, 2, 3):
    a = traces((0, 1, 3, 9), h)
    b = traces((1, 2, 5, 7), h)
    assert [x-y for x, y in zip(a, b)] == [0]*12 + [24]
```

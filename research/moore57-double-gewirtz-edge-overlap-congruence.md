# Degree 57: a congruence coupling the two Gewirtz ends of an edge

**Status.** Conditional necessary condition for an edge at which **both** rooted transport groups preserve a Gewirtz graph. It neither proves such a seam exists nor treats the alternating/symmetric cases.

This continues the [rooted holonomy reduction and adjacent-root rectangle defect](https://github.com/eliottcassidy2000/math/tree/965b89aa4c6c0a3ce97db39319bbb6ffe21c517f/05-knowledge/results/moore57_primitive_holonomy_20261207). The earlier defect is the same quantity seen from either root; here the two marks are used jointly, rather than just counted separately. The conditional Gewirtz groups need not be automorphism groups of the putative Moore graph. See also [Gałązka–Goryainov–Grebennikov–Kabanov on the Gewirtz graph](https://doi.org/10.1016/j.jcta.2020.105349).

## Edge stencil and two commuting marks

Use the edge-rooted 56-by-56 cell grid. Let B be its adjacency matrix and M=J-I on 56 coordinates. Each cell has one neighbor in each other row and column. On two distinct cells sharing a row or column there is no grid common neighbor: they already share the corresponding exterior neighbor. On cells in distinct rows and columns, either there is an edge or their one common neighbor lies inside the grid. Consequently

    B^2 + B = 55 I + M ⊗ M.

Write H for the symmetric valency-10 Gewirtz graph on the row labels and K for that on columns. The two holonomy hypotheses say that each column-pair matching preserves H and each row-pair matching preserves K. Thus B commutes separately with H⊗I and I⊗K. On all four joint sectors with both factors perpendicular to constants, B satisfies B^2+B=56 I, so its eigenvalues are 7 and -8.

Let T count **oriented** cell-grid edges (i,j)→(i',j') with H[i,i']=K[j,j']=1. There are 172,480 oriented cell edges in total and 31,360 marked by each of H and K separately: there are 560 ordered adjacent row (or column) pairs, each giving a matching with 56 edges.

## Joint trace test

The two nonconstant Gewirtz eigenspaces have eigenvalues 2,-4 and dimensions 35,20. For a Gewirtz adjacency H the projectors are

    E_+ = (H + 4I − J/4)/6,
    E_- = (−H + 2I + J/7)/6.

Likewise for K. Only distinct coordinates contribute to the trace with B. Expanding the product of the projector entries gives

    tr(B|++) = (T - 4900)/36,
    tr(B|+-) = tr(B|-+) = (6160 - T)/36,
    tr(B|--) = (T - 5440)/36.

For example the numerator on ++ is T − (31360+31360)/4 + 172480/16. The dimensions of the four sectors are 1225,700,700,400. A sector of dimension N with m eigenvalues 7 has trace 15m−8N. Hence all four tests give the same exact arithmetic constraint:

    T = 400 + 540k,   0 ≤ k ≤ 57.

The dimension counts for eigenvalue 7, in sector order ++,+-,-+,--, are

    645+k, 384−k, 384−k, 204+k.

Thus in undirected counts the two marks overlap in 200 mod 270 edges. They cannot be disjoint or identical: they share at least 200 edges and each marks at least 90 edges missed by the other (since the largest allowed oriented overlap is 31,180). The one-root analyses do not constrain this overlap directly. The congruence does not assert feasibility of any of its 58 arithmetic values.

A useful next test is to apply this stencil to any proposed pair of Gewirtz matching tables, before searching for compatibility across more edges. For a coupling that preserves only one Gewirtz graph, the second spectral projection is not available and this proof does not apply.

## Exact arithmetic replay (Python 3)

```python
patterns = []
for T in range(31361):
    numerators = (T-4900, 6160-T, 6160-T, T-5440)
    dims = (1225, 700, 700, 400)
    dividends = tuple(t + 288*n for t, n in zip(numerators, dims))
    if any(x % 540 for x in dividends):
        continue
    m = tuple(x//540 for x in dividends)
    assert all(0 <= a <= b for a, b in zip(m, dims))
    assert sum(m) == 1617
    k = len(patterns)
    assert T == 400 + 540*k
    assert m == (645+k, 384-k, 384-k, 204+k)
    patterns.append(T)
assert len(patterns) == 58 and (patterns[0], patterns[-1]) == (400, 31180)
```

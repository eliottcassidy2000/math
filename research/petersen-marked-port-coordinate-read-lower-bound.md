# Reading the Petersen branch with physical edge queries

Companion to [the six-matching comparison](./harborth-petersen-six-matching-energies-miss-the-branched-exit.md). At the fixed deleted vertex u0, suppose the six named matching energies are already known. Reading a single arbitrary named squared edge current never suffices universally; three suffice. Furthermore no two *linear* edge-square reads recover the target, even when restricted to genuine integer circulations. The nonlinear two-read case is not settled here.

Use the edge order x0 through x4, y0 through y4, s0 through s4 as in the companion. Every circulation off the deleted star has the four-parameter description
`x=(0,a,b,c,0), s_i=x_(i-1)-x_i, y0=t, y_i=y_(i-2)+s_i`,
where the last recurrence is evaluated at i=2,4,1,3 and the remaining equation holds because the s_i sum to zero. The target is P=y0²+s1²+s4².

## One physical read, even with an adaptive choice, fails

Consider four assignments of (a,b,c,t):
`(-1,-1,-1,0), (0,-1,0,0), (-1,0,0,1), (0,0,-1,1)`.
All have energy 6 and every matching absorbs 2. Compare the middle assignment (0,-1,0,0) against each of the other three. It has P=0, and each of the others has P=2. The union of their coordinate agreements with the middle assignment contains every named squared-edge site. This is checked directly by the displayed linear parameterization. Even if a site is chosen using the six readings, those are common to the four assignments and some pair agreeing at the chosen site has different P. Queries of P as a precomputed sum are not physical single-edge reads.

## Exact linear-rank replay

For a quadratic form Q, encode it by evaluations on the four standard basis vectors e_i and their six pairwise sums e_i+e_j. These evaluations determine Q since the first four give diagonal coefficients and subtracting two of them from a pairwise sum gives the cross coefficient. Use the 15 rows for squared edge forms and sum each matching's five rows to make the six fixed rows M. Over Q, rank(M)=6. For each two-element bank B of nonzero edge-square rows, adjoining the P row to (M,B) increases rank by one. A short exact replay (Sage):

```python
from itertools import combinations
ms = [[1,3,6,7,10],[2,4,7,8,11],[0,3,8,9,12],
      [1,4,5,9,13],[0,2,5,6,14],[10,11,12,13,14]]
def values(v):
    a,b,c,t = v
    x = [0,a,b,c,0]
    s = [x[(i-1)%5]-x[i] for i in range(5)]
    y = [t,0,0,0,0]
    for i in [2,4,1,3]:
        y[i] = y[(i-2)%5]+s[i]
    return vector(QQ, [w*w for w in x+y+s])
e = list(identity_matrix(QQ,4).rows())
samples = e + [a+b for a,b in combinations(e,2)]
W = matrix(QQ,[values(v) for v in samples]).transpose().rows()
M = [sum(W[i] for i in m) for m in ms]
P = W[5]+W[11]+W[14]
assert matrix(M).rank() == 6
for i,j in combinations([i for i in range(15) if W[i]],2):
    assert matrix(M+[W[i],W[j],P]).rank() == matrix(M+[W[i],W[j]]).rank()+1
for i in range(15):
    r = values((0,-1,0,0))
    assert any(values(v)[i] == r[i] for v in [(-1,-1,-1,0),(-1,0,0,1),(0,0,-1,1)])
```

The dual viewpoint from the [Codazzi energy note](https://github.com/eliottcassidy2000/math/blob/4c6f40fda45615f54d1308a7f93325db2cdf2c7e/research/riemann-codazzi-petersen-kuratowski-energy.md) explains precisely why a suppressed two-edge branch doubles its current cost but halves its conductance. The present readout obstruction concerns physical currents, not the minimum on the dual tensor space and not a scalar reconstruction on that space.

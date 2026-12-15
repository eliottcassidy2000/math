# Native-rank labelled Newton reads with polynomial preprocessing

There is a third resource besides [replication rank](https://github.com/eliottcassidy2000/absolute-shtuka/commit/6acd499ec4d7e299a911c9a7aaaf8208efb44761) and [ramification](https://github.com/eliottcassidy2000/math/commit/01275d77361033eed45c2ff137f6749809b09a05): the degree permitted when preprocessing each named element. This note allows a nonlinear polynomial in each factor before computing one Newton polygon. It does not improve the budgets for the original linear tag model or the [linear companion menu](https://github.com/eliottcassidy2000/math/commit/b68a11dfb4f476f33bdbda6fbab15d9b2bf8ffcc).

## Exact degree–ramification trade at native rank for full depths

Take g equal-degree unramified comparison factors over a complete DVR S, with integral depths v_i. In a comparison extension of ramification E write ω^E=π. Each factor may be preprocessed by a fixed polynomial of degree at most B over the comparison DVR, to yield the same native operator rank. Recover all the *named* depths, unbounded, from its one Newton polygon.

The exact condition is **EB≥g**. For sufficiency use the common exponent B and tag i by
```
y_i = ω^(i−1) x_i^B .
```
Its valuation is EBv_i+i−1, whose residue modulo EB identifies the factor. The original rank is unchanged. In particular no scalar extension and no extra rank are required when polynomial degree g is permitted; the cost has moved to degree and raw coefficient precision.

For necessity, each preprocessing polynomial must vanish at zero and be nonzero as a polynomial. A nonzero constant term gives the same output valuation for all large scalar input depths, defeating unbounded depth recovery even with the other factors fixed. Write m_i for the order of vanishing of polynomial i at zero, 1≤m_i≤B. On scalar inputs π^v for sufficiently large v, its output valuation is exactly a_i+Em_i v, where a_i is the valuation of the lowest-degree nonzero coefficient. Higher terms cannot tie once v grows. If two of these arithmetic tails intersect, they intersect infinitely often. Choose two common slopes and exchange their assignment across the two equal-rank factors. This preserves the entire Newton polygon but changes the named depths. Thus the tails have to be disjoint; their densities sum to Σ1/(Em_i)≤1, implying g≤EB. This is a lower bound for a Newton read, not for arbitrary inspection of coefficient unit parts.

## A fixed clipped horizon needs only quadratic preprocessing

For a prescribed N≥1, even **degree two and no ramification** suffice at native rank for any g. Transform factor i by
```
y_i = π^(2N(i−1)) (x_i^2 + π^(2N−1)).
```
The two summands cannot cancel at the minimum because their valuations have different parity. Therefore the depth of y_i is 2N(i−1)+2v_i when v_i<N, and 2Ni−1 whenever v_i≥N, including x_i=0. The disjoint slope bands [2N(i−1),2Ni−1] recover both the label and the clipped depth. This uses a different polynomial for each N; it does not contradict the density lower bound for a single transform recovering all depths. The precision scale is the slope ceiling 2Ng−1 in original uniformizer units, rather than in a ramified uniformizer. Undoing such a tag requires the input slot to be named before taking the operator, just as with the ramified alternative.

Neither construction replaces Project 04's source-linear coefficient equations or establishes a global comparison. They give an explicit alternative for a local observer that is allowed to spend nonlinear preprocessing degree.

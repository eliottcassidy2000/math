# Sharp triangular overlap in the Project 11 filtration approximation

## Verified source edge

The original pinned [P.M26432](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M26432.lean#L85-L132) proves w578960 (rectangular overlap majorant), then w192371 (uniform squared metric bound 16 R² epsilon). Its original caller [w564720](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M26432.lean#L208-L223) uses that bound to choose a tolerance for approximation by finite-range filtrations. The metric identity is [P.M60512, w398145](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-11/src/P/M60512.lean#L95-L109), with w282760 the directed overlap. Current reading-edition main remains b94ced414a1893f51b2353db4d3609de3b637ff7. Its [auxiliary rewrite](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/b94ced414a1893f51b2353db4d3609de3b637ff7/Edition/P/Auxiliary/F/FiltrationApproximationAndMerging.lean#L90-L137) retains 16, and the [Project 11 reading](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/b94ced414a1893f51b2353db4d3609de3b637ff7/RationalAbc/LocalEstimate/FiltrationApproximation.lean#L108-L155) also retains 16. Original-to-reading declarations are aligned in [the approximation ledger](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/b94ced414a1893f51b2353db4d3609de3b637ff7/data/abc-filtration-approximation.tsv).

## Sharp bound and an inhomogeneous version

Use descending filtrations x,y that are top at times at most -R and bottom at times above R. Write e_xy(t)=rel(x(t),y(t)). If b<a, monotonicity in each argument gives
```
rel(x(a),y(b)) <= min(e_xy(a),e_xy(b)).
```
This inequality simultaneously uses both coordinates of the marked threshold cell. The same integrand is zero when a>R or b<=-R. Thus, for r>0, the overlap has a triangular rather than rectangular envelope:
```
O_xy(r) = integral rel(x(a),y(a-r)) da
        <= sup(e_xy) * max(2R-r,0).
```
Plugging both directions into the source metric formula proves
```
dist(x,y)^2 <= 4 R^2 (sup(e_xy)+sup(e_yx))
           <= 8 R^2 epsilon
```
under the source's symmetric epsilon bound. This only uses the source's order monotonicity and metric identity.

More precisely let E_xy(s)={t : e_xy(t)>s}, and write |E| for Lebesgue length. Integrating the minimum over the ordered half of each product E_xy(s) × E_xy(s) and using Tonelli gives
```
dist(x,y)^2 <= integral_{s>=0} ( |E_xy(s)|^2 + |E_yx(s)|^2 ) ds.
```
The comparison is valid for bounded measurable error profiles, including the source profiles. Consequently an error at most epsilon supported on a set of length L in each direction costs no more than 2 epsilon L² in squared distance; the ambient window 2R need not be charged. A weighted nested Ferrers board computes exactly the right-hand side for step profiles: a horizontal slice contributes the square of its current number of live cells (with widths replacing unit counts). This is the exact order-to-board transfer, not a statement about prime gaps.

### Equality and source-compatible replay example

In a two-dimensional vector space with dimension valuation, use distinct coordinate lines A,B. Both filtrations are top before the common interval (u,v], bottom after, and constantly A and B on it. The two errors equal 1 on (u,v]; both overlaps are exactly max(v-u-r,0). The source metric identity gives exactly 2(v-u)². Taking (u,v]=(-R,R] attains 8R². More generally take independent two-dimensional blocks with pairwise nested marked intervals; each block contributes 1 on its interval. Those nested intervals give equality in the full profile inequality: for any ordered pair b<a, the count of intervals containing both is exactly the smaller of the two endpoint counts. Equality follows by summing the block contributions. Disjoint intervals need not give equality.

In the density caller, its sufficient tolerance can therefore use the denominator 8R²+1 rather than 16R²+1 for the same truncation radius, using the same comparison in both directions. This is a mathematical audit and proof, not a claim that a revised Lean file has been compiled. It tightens one analytic comparison; neither existence of the global arithmetic object nor any all-prime height or Frobenius transport is inferred.

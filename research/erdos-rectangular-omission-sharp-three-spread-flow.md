# Three pages of spread can be forced on a rectangular omission host

[Shannon's exact unit-spread theorem](https://github.com/eliottcassidy2000/math/blob/7155548e33f52b5c9428a8686cbb4f7fd88e9cfc/research/shannon-erdos-rectangular-omission-unit-page-spread.md) distinguishes the two shores. Above unit spread, an exact small flow test decides the remaining case. In particular spread 3 is sometimes necessary even when both shores separately admit the same width-two band. This is a theorem for the shared omission host of #600/#1033, not an extremal result for arbitrary graphs.

Use a apexes, b rows, c columns, tally N>=0, omission margins u_i,v_j and page counts P_ij=a-u_i-v_j+N_ij. Always spread <=3: write a=qbc+d, first put q copies in every tally cell, then place d 0/1 marks with balanced margins. For the latter, assign floor(d/b) or ceil(d/b) consecutive cyclic columns to each row, starting each row at the column following the previous row's end, so the column margins differ by at most one too. In P, the two residual margin terms each have spread at most one, as does the 0/1 tally. The uniform part only translates the pages.

## Exact width-two test using at most three line types on each shore

For an integer lower page bound m with m<=a(b-1)(c-1)/(bc)<=m+2, the row omission u must satisfy
```
0 <= (c-1)(a-u)-cm <= 2c,
```
and the column inequality is its transpose. For b,c>=3 there are at most three integer values on each shore. Enumerate their multiplicities with the correct shore sizes and weighted total a. For fixed margins write P=m+Y. In a pair of quota types u,v, the bounds on Y are
```
L_uv=max(0,a-u-v-m) <= Y_ij <= 2.
```
Subtract these lower bounds from the row and column requirements. Reject if any lower bound exceeds 2 or any residual quota is negative. Aggregate remaining row supplies and column demands by type. An edge between types of multiplicities r,s has capacity r*s*(2-L_uv). Test the usual bipartite flow cut inequalities. The margins pass iff the flow is feasible. Necessity follows by summing cells. Conversely distribute type-edge flow uniformly among cells of that type pair to obtain a feasible fractional solution for every individually named row and column. Integral network flow on the original cell graph then gives an integer solution with the same row/column requirements and capacities. Recover N from P. This reduction leaves at most three row types and three column types, without claiming a single scalar density controls the answer.

## A named obstruction at (a,b,c)=(21,4,14)

The mean page count is 14*5/8=14.625, so only bands starting at 13 or 14 need checking. At m=14 the row sums must lie in [196,224]. The only individually eligible omission quotas are u=4 and u=5 (sums 221,208); they cannot give total 21 across four rows. At m=13, the row inequality forces three rows of quota 5 and one of quota 6; the latter row must have sum 13 in Y=P-13. On the column side the only eligible quotas are 1,2,3, with Y-columns of sums 8,5,2. Since fourteen column quotas sum to 21, at least seven are quota 1. Each such column is full (all four entries 2). These columns alone force at least 14 in the named quota-6 row, exceeding 13. The margins are individually possible on both shores at m=13, but their cells cannot be glued. Thus the exact minimum spread is **3**.

There is also a smaller example (11,4,10), where the row shore forces its width-two band's lower end to be 7 and the column shore forces 6, so even the interval tests disagree. The universal bound and small flow criterion apply to all a, not only the first residue block; uniform construction handles upper bounds, but the width-two test does not assume a given large tally can be reduced by subtracting its uniform part.

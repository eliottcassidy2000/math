# Odd-shore two-port books: exact extrema and the single simultaneous obstruction

This closes the odd-b two-port bookkeeping model left by [the divisible-shore construction](https://github.com/eliottcassidy2000/math/blob/3d801d1e2cc2e351c92a29a23b6c66030cd2dce6/research/euler-erdos600-1033-either-port-divides.md). Let A,B,C have sizes a,b,c, with b>=3 odd. Every A-site chooses exactly two B-sites and t distinct C-sites (1<=t<=c), and B×C is complete. A page is a triangle. The AB and AC edges already have t and two pages respectively. We require coverage when every BC edge lies in a triangle. This is a particular shared-class host, not the unrestricted #600 limit or the sharp #1033 degree optimization.

Put
```
l = floor(2a/b), u = ceil(2a/b), L = floor(at/c), U = ceil(at/c).
```
Then:
- The minimum maximum book is exactly K*=max(2,t,ceil(tu/c),ceil(2U/b)).
- Full coverage is possible iff tl>=c and 2L>=b.
- More generally, given K>=max(2,t), full coverage and cap K are simultaneously possible iff tl>=c, 2L>=b, tu<=cK and 2U<=bK, **except** when t=K=2 and 2a=bc-1 with c odd. In that exception the two requirements are individually possible but not simultaneous.

The row and column inequalities are immediate: some B vertex has at least u and some has at most l A-neighbors, and its sum of BC books is t times that number. The analogous C sum is twice its number of A-neighbors.

## One cycle of paired B-ports with movable C phase cuts

List 2a consecutive names around the cyclic order of B and take consecutive pairs of this list as B-neighborhoods. Because b is odd, pair starts run through all edge positions by step two, so each B-cycle edge i gets multiplicity d_i in {floor(a/b),ceil(a/b)} and the B-degrees d_(i-1)+d_i are balanced (l or u).

Now group by B-cycle edge i and choose a start phase for that group's C clock. Its d_i rows take successive blocks of t distinct names on the C cycle. The coverage profile of group i on C is q_i plus the indicator of a cyclic interval of length x_i, where
```
t d_i = c q_i + x_i,   0<=x_i<c.
```
The BC row at B vertex i sees exactly the two neighboring groups. Let g_i be the start phase of group i minus the end phase of group i-1, modulo c. Thus the phases exist iff the chosen gaps sum to -at modulo c. Phase zero at a seam makes the two intervals adjacent, hence produces the locally balanced row. At a seam with one zero remainder the other interval may start anywhere.

For positive x_(i-1),x_i the allowed gaps are particularly simple. If their sum is at most c, disjointness is achieved exactly by the integer interval
```
0 <= g_i <= c-x_(i-1)-x_i   (mod c).
```
If their sum is at least c, complete union is achieved exactly by
```
c-x_(i-1)-x_i <= g_i <= 0   (mod c).
```
These follow by fitting the second cyclic interval into the complement of the first, or requiring that it contain that complement. In the equality case both say g_i=0. An upper cap K imposes disjointness only when the baseline q_(i-1)+q_i equals K-1 and both remainders are nonzero; with a smaller baseline even two overlaps fit. Coverage imposes complete union only when that baseline is zero. The marginal row inequalities guarantee the required inequalities of interval lengths. A free seam absorbs all the total phase discrepancy; else the attainable gap sums are the ordinary integer interval obtained by summing all lower and all upper endpoints.

## All-constrained cases

- **All seams require disjointness.** Every q_(i-1)+q_i=K-1. Odd b then forces every q_i=q and K=2q+1. Write S=sum x_i=at-bqc. The gap sums range from 0 to bc-2S. A number congruent to -S exists in the interval iff there is a multiple of c in [S,bc-S], equivalently S<=c floor(b/2). This is exactly 2U<=bK in the current case.
- **All seams require complete union.** All q_i=0; S=at. The gap interval is [bc-2S,0]. Closure is equivalent to S>=c ceil(b/2), exactly 2L>=b.
- **Both types, with neither a free seam nor a zero remainder.** For some neighboring pair both q_i are zero; since consecutive group sizes differ by at most one and t<=c, all q_i belong to {0,1}. Across a transition between a 0 and a 1, the baseline 1 is positive, so the seam is a disjointness seam and K=2. Thus t<=2. If t=1 or if t=2 and c is even, the change of quotient from 0 to 1 gives a zero remainder, impossible in this case. Therefore t=2 and c is odd. Low groups have size (c-1)/2 and remainder c-1; high groups have size (c+1)/2 and remainder 1. Two high groups cannot be consecutive, by the local cap. Writing z for the number of high groups, there are b-2z low-low seams. The mixed seams are tight (their gap is zero) and each low-low seam permits gaps [-(c-2),0]. The attainable interval after adding S is centered at bc/2 and has width (b-2z)(c-2). For odd b it contains a multiple of c iff that width is at least c. The positive odd number b-2z gives this whenever it is at least three. Otherwise z=(b-1)/2 and 2a=bc-1.

This proves sufficiency in every other case, including each objective separately. In the exceptional case the contradiction is not a feature of the cyclic construction. A cap-two BC ledger with t=2 has every B A-degree at most c, and every C A-degree at most b. Its degree sums are 2a=bc-1 on both shores, so exactly one row and one column have a deficit, of two page incidences each. Their deficits must meet at their shared cell; that cell has zero pages. Full coverage is impossible at the same time. The smallest example is a=4,b=c=3.

The essential transfer is to keep the phase gaps separately until the actual cyclic closure test. This is the same operation as the [distinct cuts in marked gluing](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) and the [sharp wrapped return ledger](https://github.com/eliottcassidy2000/math/blob/d285dfc6bc38a40a03701e1caf0a87dbaacc7306/research/y555-ramified-return-full-six-slot-smith-law.md), though the obstructions here are ordinary integer page counts. Balanced C degrees for the #1033 objective, and unrestricted book extrema outside this host, are separate targets.

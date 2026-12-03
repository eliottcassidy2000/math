# Zeckendorf stripe cuts in a degree-57 Moore function

This is a necessary condition on a 56-symbol witness, not a
construction or nonexistence proof.

Use the exact edge-grid rule of
[the prior recursion](../moore_recursive_ternary_rule_20261203/README.md).
The state is (i,a); the third input j sends it to (j,P_ij(a)).
The diagonal move is identity. Each P_ij is reciprocal with
P_ji, the outputs P_ij(a) sweep the alphabet at fixed i,a,
and for i!=j the outputs P_kj(P_ik(a)), k!=j, sweep all
symbols except a. These are not color indices: A/B/C are an
optional view of the carried symbol.

From [the color cache](../color_ferrers_ropes_tournament_seams_20261203/README.md),
the A,B,C populations at lengths 1,3,8,13,21,34,55,56 are
(0,0,1), (1,1,1), (3,2,3), (5,3,5), (8,5,8),
(13,8,13), (21,13,21), (21,13,22). In particular the nested
cuts 21=8+13 and 55=21+34 add those populations componentwise.
The 56th cell is C. It can either join the C class or be
remembered as a fourth singleton. The giant split here is a
cut of the carried alphabet, not a claim about an invariant
set of rows or graph vertices.

## The exact route ledger for common symbol colors

Write M=I+D for the closed-neighborhood matrix of the q by q
grid, q=56, D for the edge-residual adjacency. For ordered i!=j
write T_rs for the number of direct moves from color r in row i
to color s in row j, assuming all rows use the same subsets of
the alphabet, of sizes m_r. The number of genuine two-hop
responses between those parts is

    m_r*m_s - [r=s]*m_r - T_rs.

Indeed each unequal ordered pair of symbols occurs once as
direct or genuine two-hop output; equal ones are excluded.
For each source row i, summing the direct counts over all
destination rows (include the identity for diagonal colors)
gives exactly m_r*m_s by the one-step Latin law. For 21/13/22
this gives 57,176 cross-color undirected edges in total. Treating
the 56th cell separately gives 58,352. These numbers do not
require an assumption of random matchings.

## Bound under independent row-by-row repartitioning

Allow a different partition of row i for each i, keeping the
class sizes m_r. For a single part S, put m=|S intersect row i|,
t_a=|S intersect column a|, and x=1_S. The identity

    M^2-M=qI+J-R-C

with row and column equivalence matrices R,C follows from the
one- and two-hop rules (see the prior recursion). The spectrum
of D is 55 on constants, -1 on row-constant zero-sum and
column-constant zero-sum contrasts, and 7,-8 on the space
with both margins zero. For instance M kills each of the two
contrast subspaces by the two Latin partitions; on the
zero-margin space the identity reduces to M^2-M=56I.

The centered vector z=x-(m/q)1 has zero row sums, squared
norm m(q-m), and squared projection onto the column contrast
space c=(sum_a (t_a-m)^2)/q. If u is its squared projection
onto the -8 eigenspace, the cross-edge count is exactly

    cut(S) = 48*m*(56-m) + 8*c + 15*u.

There is a small integer correction when 7 does not divide m.
Set Delta=8c+15u. The vector (D-7I)z has squared norm
64c+225u <=15Delta. Entrywise it is the integer vector Dx
minus 7x plus the constant -6m/7, and its entries sum to zero.
If r is the fractional part of 6m/7, the squared norm is at
least q^2*r*(1-r): among integers with the prescribed mean,
moving mass from two entries differing by at least two toward
each other reduces the sum of squares. Thus if m=13,22, or 1,
the squared norm is at least 384, and Delta is an integer
at least 26. For m=21 the base inequality suffices.

Summing the cuts and dividing by two yields:
- 21/13/22: at least 49,034 of the 86,240 residual edges
  cross between different colors;
- 21/13/21/1: at least 50,042 edges cross.

This is robust against independently changing the cut in
each row. It rules out using the Fibonacci color cuts as
disconnected packets even with moving boundaries, not using
them as a search schedule. The useful next object is the
actual transitions across the cut; recording just their
counts loses which routes coincide. The inequalities are
not asserted sharp. Background on reciprocal matchings:
[Smith–Montemanni](https://www.mdpi.com/2227-7390/14/23/4318).

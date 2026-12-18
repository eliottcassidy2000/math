# Exact two-hard-point multicover frontier above the pencil budget

The [projective hyperplane multicover](https://github.com/eliottcassidy2000/math/blob/e9af9bf6f9a8d0d8280b902a03ab66e9a753536c/research/weil-projective-hyperplane-multicover-greedy-griesmer-and-distinct-tests.md) handles uniform demand in every dimension, and the [one-hard-point law](https://github.com/eliottcassidy2000/math/blob/6f46f9124a797bfb1a450bf52862993979fbec07/research/projective-plane-line-multicover-uniform-and-one-hard-point.md) handles heterogeneous demand at a single point. Here is an exact two-hard-point rule in any finite projective plane of order q, with repeated line types allowed.

Take different points P,Q. Every other point demands b covers; P demands h_P≥b and Q demands h_Q≥b. A bank of N lines necessarily satisfies
```
floor((N−h_P)/q) + floor((N−h_Q)/q) ≥ b .
```
For **N≥(q+1)b** this is also sufficient (with h_P,h_Q≤N). In particular, at those budgets the maximum common coverage of P and Q is exactly N−q ceil(b/2). The floor penalty for odd b cannot be evaded by using arbitrary lines outside both pencils.

## Necessity: the off-seam grid

Let L=PQ. Let A count all test lines through P but not Q, B those through Q but not P, and C those through neither. The q² off-L points form a q×q grid, with the q noncommon P-lines as rows and the q noncommon Q-lines as columns. A test through neither P nor Q hits exactly one point in every row and in every column. A copy of L hits none of the grid.

A row with multiplicity a must satisfy qa+B+C≥qb by summing its q demands. Thus every P-row has multiplicity at least b−floor((B+C)/q), giving
```
A ≥ q (b−floor((B+C)/q)).
```
But B+C≤N−h_P and A≤A+C≤N−h_Q. Taking the second floor gives the claimed inequality. This proof needs only plane incidence, not coordinates.

## Sufficiency and latitude for a shared line

Choose nonnegative integers a,c with a+c=b, qa≤N−h_Q and qc≤N−h_P. Such a choice is exactly what the floor condition supplies. Take a copies of every P-row, c copies of every Q-column, and N−qb copies of L. Grid coverage is exactly b. The common line has at least b copies at the stated budget, so all its other points pass; P and Q receive N−qc and N−qa. If both hard demands are equal, the floor condition is exactly h≤N−q ceil(b/2). As an example, in order 3 at ordinary demand 3, a 12-test bank can cover each hard point at most six times, not seven; a grid with row multiplier 1, column multiplier 2 and three copies of the shared line gives hard coverages six and nine.

The condition is only claimed sufficient at or above the pencil budget. Below it the other points on L can constrain the bank, just as the one-hard-point law has nontrivial incidence jumps. This is a comparison-bank theorem, not a result about Gilbreath's prime edge.

Exact small check: enumerated all line multisets of total N for (q,b,N)=(2,1,3),(2,2,6),(2,3,9),(3,1,4),(3,2,8), checking all 148 pairs of demands h_P,h_Q in [b,N]. Every result agrees with the displayed floor test.
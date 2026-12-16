# Typical actual merger tables need a multiplicatively larger parity crop

Shannon exhibited [actual signed Collatz merger families with a square-root additive crop gap](https://github.com/eliottcassidy2000/math/blob/c626a369e121c56af686a3da011e423a52a1c80d/research/collatz-actual-mergers-sharp-square-crop-parity-gap.md). In those same fixed progressions, **a density-one subset needs a parity crop larger than the exact crop by a factor tending to infinity**. No extra moduli or modified trajectories are needed, and parity queries can be adaptive. This is a measurement statement at the named premerger checkpoint; it says nothing about descent or the growth of one orbit.

Fix an even gap g>0, and compare ordinary residues in tables m and m+g with m odd. Take m in [X,2X] and a common coordinate crop 0<=i,j<=L<X. Its permitted cells are indexed by products P=ij. If the residues mod m and mod m+g have different parity, then their quotient floors have different parity, because both moduli are odd. In particular there is an integer j>=1 such that
```
j m <= P < j(m+g).
```
This necessary condition includes *all* wrap orders, not just the first one. Each P<=L² admits at most O(L²/X) choices of j; each pair (P,j) admits at most g+1 integer m, since P/j-g<m<=P/j.

Let A(L²) count distinct products in the L by L multiplication table. The number of smaller orders in [X,2X] distinguishable by any parity cell is therefore
```
O_g( (L²/X) A(L²) ).
```
Here and below take L>=sqrt(X). By [Ford's multiplication-table estimate, Corollary 3](https://annals.math.princeton.edu/2008/168-2/p01),
```
A(L²) << L² / ((log L)^delta (log log L)^(3/2)),
delta = 1-(1+log log 2)/log 2 = 0.086071... .
```
Set L=floor(sqrt(2X) K(X)), with K=(log X)^(delta/4)(log log X)^gamma and gamma<3/8. The proportion of potentially distinguished orders in any *fixed* progression on [X,2X] is then
```
O_(g,progression)( (log log X)^(4 gamma−3/2) ) = o(1).
```
Passing from dyadic intervals to growing initial intervals gives the corresponding relative density-one statement. One must not apply the one-wrap condition at this radius: several wraps are possible, which is why the factor O(L²/X) was kept explicitly.

For such m, an exact residue distinguishes at radius R=ceil(sqrt(m)): below R no product reaches m; at (R,R) the smaller table wraps and the larger either has not wrapped or returns a different residue. For each fixed g this argument is valid for all sufficiently large m. But on the density-one set no parity read at radius L distinguishes; no strategy based on earlier identical replies can help, even with adaptive choices (or private randomness). Therefore the parity radius divided by R is at least (1-o(1)) K(X). Even the choice gamma=0 gives divergent factor of order (log X)^0.021517....

For the actual signed Collatz checkpoint use g=12 and the previously proved progressions m=297 or 1227 mod 1536. The argument counts all integer m with a separating product, then bounds the exceptional subset in each progression using its positive fixed density. It requires no Ford estimate tailored to arithmetic progressions and makes no claim for rare or shrinking congruence classes.

Archive transfers: [the rooted trace cut code](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) motivates separating a nonexistent observable from a query-efficiency claim; [prime-ending braid and wheel signs](https://github.com/eliottcassidy2000/math/blob/92d624919e7cc19415c07463eef89804c64b764e/05-knowledge/results/prime_ending_braid_wheel_magic_ghost_20261209.md) distinguishes real input support from an arbitrary modular model; [guarded Ferrers allocation](https://github.com/eliottcassidy2000/math/blob/e902889af448c3e84dd6b3887a47cc4b0d78702b/05-knowledge/results/guarded_ternary_ferrers_decimal_metagraph_collatz_20261209.md) motivates keeping the product fiber instead of averaging the parity cells.

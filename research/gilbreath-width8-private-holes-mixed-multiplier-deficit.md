# Mixed multipliers sharpen the maximum size of a minimal full-block wheel cover

Let (p>8), (N=p-1), and let (S) be a minimal filling family of full width-eight next blocks on one fixed stem, expressed by their multiplicative mark residues relative to the seam. There are (r=|S|) distinct nonzero marks (zero is already in the stem). Retain one private missing residue per mark and call the set of chosen residues (P). The induced incidence graph between (S) and (P), for the eight multipliers (1,ldots,8), is exactly a matching of size (r).

**Claim.** (r\le\lfloor12(p-1)/23\rfloor). This sharpens the [single private-column degree bound](https://github.com/eliottcassidy2000/math/blob/b163d3cf4367fafbef31d726fddb3ebcb70063f9/research/gilbreath-quadratic-wheel-private-hole-large-obstruction.md) of (8(p-1)/15); it is not an attainment claim. The known lower construction still gives ((p-1)/2-2) infinitely often.

Count edges from marks outside (S) to residues outside (P). The graph on two copies of the units is eight-regular. The two forbidden shores have (8r) incidences each and their intersection has (r). The exact number of edges left is (8N-15r).

Identify the two copies through the seam and put (D=S\cap P). For (h\in D), the private owner of (h) is (h) itself, since multiplier 1 is present. For (i,t\in\{2,3,4\}) with (it\le8), (h/i\notin S) and (th\notin P); the first follows from privacy of (h), the second because the selected mark (h) has exactly one edge into (P). Thus ((h/i,th)) consumes a real leftover edge with multiplier (it).

* Multiplier 4: ((i,t)=(2,2)) consumes (|D|) distinct edges.
* Multiplier 6: use ((2,3)) alone for (|D|) distinct edges.
* Multiplier 8: ((2,4)) and ((4,2)) consume **disjoint** banks of (|D|) edges. If their first coordinates coincided we would have (h'=2h) with (h,h'\in D), impossible because (h') is private and the distinct selected mark (h) reaches it using multiplier 2.

The multipliers 4, 6, 8 are distinct modulo (p). Hence (8N-15r\ge4|D|\ge4(2r-N)), giving the claimed bound. The deficit uses the literal (2\times4=4\times2) overlap but charges two distinct physical edges; a count that forgets the mark cannot make that distinction. At (p=241) the upper bracket drops from 128 to 125, against the explicit 116-branch construction.

This is a bound on synthetic full-mask wheel covers, not a claim about consecutive primes or Gilbreath's conjecture.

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

## Six multiplier banks bring the bound to \(\lfloor34(p-1)/67\rfloor\)

For \(j\in[8]\), write \(D_j=jS\cap P\). Every \(D_j\) has at least \(2r-N\) members. A route \((j,i,t)\) with \(i,t\ne j\) and \(it=jk\) maps \(h\in D_j\) to \((h/i,th/j)\), a leftover edge of multiplier \(k\). Its owner is \(h/j\). The edge is leftover because \(i\ne j\) and \(t\ne j\), just as in the case \(j=1\).

For two routes \((j,i,t),(J,I,T)\) in the same multiplier bank to collide, the private holes must obey \(h'/h=I/i\). If either \(iJ/I\) or \(jI/i\) is an integer from 1 through 8, one of the owners reaches the other hole. The owners cannot coincide for distinct \(j,J\) because each owner is assigned precisely one private hole. For equal \(j=J\), the two listed routes in any bank have different \(i,I\), so the putative collision again has distinct owners. The following banks meet the stated pairwise check (the exact integer products are enough at every \(p>8\)):

| multiplier \(k\) | disjoint routes \((j,i,t)\) |
| --- | --- |
| 1 | (4,2,2), (6,2,3), (6,3,2), (8,2,4), (8,4,2) |
| 2 | (2,1,4), (2,4,1), (6,3,4), (6,4,3), (8,4,4) |
| 3 | (2,1,6), (4,2,6), (8,4,6) |
| 4 | (1,2,2), (2,1,8), (3,2,6), (4,2,8), (6,3,8) |
| 6 | (1,2,3), (2,4,3), (4,8,3) |
| 8 | (1,2,4), (1,4,2), (2,4,4), (3,4,6), (3,6,4) |

The 26 routes give at least \(26(2r-N)\) leftover edges. Therefore \(8N-15r\ge26(2r-N)\), or \(r\le\lfloor34N/67\rfloor\). At 241 the upper endpoint is **121** and the explicit lower endpoint remains 116. The bank also gives the finer distributional bound \(8N-15r\ge4|D_1|+6|D_2|+3|D_3|+4|D_4|+5|D_6|+4|D_8|\).

Proof motifs come from separate archive lines: the Petersen [named matching marks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) preserve the identity of the owner; [frieze orientation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/frieze-orientation-square-class-and-ferrers-color-layers.md) distinguishes a product from its oriented presentation; the [binary seam decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/matrix-tournament/binary-seam-syndrome-decoder.md) keeps the physical contacts rather than just the aggregate weight.

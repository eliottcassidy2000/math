# Local moves among the minimum span-200 fences

The [global minimum modulus certificate](https://github.com/eliottcassidy2000/math/blob/5c71a58c6a61507f296781cb53ea3a05b8b3cee4/research/gilbreath-span-200-global-minimum-fence-modulus.md) fixes the prime set to all primes through 71. It does not fix their residues. The [explicit witness](https://github.com/eliottcassidy2000/math/blob/caeec81b03fe5eae27fd1fb43f1e2a06c49c20e6/research/euler-gilbreath-span-200-smaller-composite-fence.md) has **no valid one-prime change, but exactly five valid two-prime changes**. The complete list of neighbors at distance two, in starting-residue notation, is
```
(47→9, 53→40)
(47→4, 71→5)
(53→20, 67→2)
(53→16, 71→10)
(67→44, 71→56)
```
Thus at the original vertex the graph of allowed pairs is K4 with the edge {47,67} removed, on prime labels {47,53,67,71}. Each listed pair has just one valid choice of new residues. This is a simultaneous repair: neither edit alone is valid.

Replay: keep all other residue choices from the source witness, and list the unprotected offsets not covered by those untouched primes. For each affected prime allow every residue except its original one and those hitting any protected offset. Test whether the union of the new rows covers the uncovered list. This exhausts all single primes and all unordered pairs; none at primes 2,3,5 has an alternative admissible row. The general version simply enumerates residue tuples on the selected affected primes. The same test up to distance four finds six fences at distance three and seven at distance four from the original. These counts are local, not a full CRT census.

The paired move is a literal counterpart of [the marked K4 comparison](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb): preserve the global certificate while changing two named registers together, even though each single report fails. These are valid minimum-modulus fences, not prime occurrences.
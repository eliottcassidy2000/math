# The XOR address routes the remaining rank tests through a sharp gate

At the median of the [pinned-source two-bit XOR core](absolute-shtuka-source-xor-core-forbids-common-scalar-law.md), write U₁,U₂,U₃ for the three view subobjects and W for the full-address subobject. The source pair clauses force
```
d(W)=d(U_i)=1/2,  d(U_i∩U_j)=1/4,  d(U_i∩W)=3/8.
```
The last number follows from the Gaussian angular wedge at correlation 1/√2. All dimensions are in the source's scalar mass convention. These numbers determine the placements of pair meets and joins relative to W, not only their dimensions:
```
U_i∩U_j ⊆ W ⊆ U_i+U_j       for every i≠j.
```

Indeed inside W, the two subspaces U_i∩W and U_j∩W each have dimension 3/8; their intersection has dimension at least 3/4−1/2=1/4. It is contained in U_i∩U_j of exactly that dimension. Faithfulness gives equality of subobjects. Modularity now gives dimension 1/2 for their sum inside W, hence that sum is W.

## Above the address gate

Put P_i=(U_i+W)/W in the ordinary quotient picture (or work with joins modulo W and difference of source dimensions). Each P_i has dimension 1/8. Distinct P_i have zero intersection: their sum has dimension d(U_i+U_j)−d(W)=3/4−1/2=1/4. For integer column probes in this quotient, a zero column is absent, and if at most two columns are nonzero the rank is exactly 1/8 per nonzero column. If all three are present and the coefficient rank is at least two, the same rule gives 3/8: a rank-two kernel would require either a common vector of two different P_i (parallel pair), or a common vector of all three (a three-column circuit); both are zero. An independent triple has no kernel either.

Therefore *all* possible nonadditivity for the quotient probes with the three original, separately used columns is stored in one scalar:
```
δ_out = 3/8 − d(P₁+P₂+P₃) ∈ [0,1/8].
```
It is read by the full-support rank-one row, and every other three-column matrix is insensitive to it. The quotient probe is realizable without altering the marks: insert a copy of W on every coordinate axis, use the original column probe, then subtract the rank of that W-frame.

## Below the address gate

The subspaces A_i=U_i∩W have pair sum W and pair meets of dimension 1/4. In the ordinary finite-dimensional dual picture their annihilators in W* have dimension 1/8 and pairwise zero intersection. The corresponding dual rank-one loss is exactly
```
δ_in = d(U₁∩U₂∩U₃) − 1/8 ∈ [0,1/8].
```
The interval also follows in the original lattice, by taking two pair meets inside one A_i for the lower bound and by pair containment for the upper bound.

Thus the exact median pair reports segregate the undetermined rank geometry into two named sides of the same marked address. The argument does not determine δ_in or δ_out, or their coupling in probes which do not put the full W-frame on the axes. Those are the next genuine mixed reads. In particular this is not a scalar gluing claim, and does not assert any extra arithmetic reconstruction.

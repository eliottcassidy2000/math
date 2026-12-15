# The canonical all-prime integral order of a finite cyclic clock

Take the address group C_m=Z/mZ and its group algebra A=Q[C_m]. Define ψ_p([a])=[pa] for every prime p and extend linearly and multiplicatively. On the address basis this is the literal one-out-arrow binary matrix of the modular clock, including its named loops. The multiplication is the separate marked law [a][b]=[a+b]; an arbitrary unlabeled functional graph does not specify it. The ψ_p commute, and act as Frobenius on R=Z[C_m] modulo p because the latter is commutative.

**The largest order in A on which all these named ψ_p are Frobenius lifts is exactly Z[C_m].** The local multiplicative guard and the stable image can both be read from the prime-address decomposition, rather than from a choice of unrelated scalar eigenlines.

## Exact local proof

For m=p^r v with p not dividing v, work over Z_p. Split the address group by CRT. The algebra Z_p[C_v] is finite étale, a product of rings of integers of unramified fields U, and ψ_p is the arithmetic Frobenius within each factor. The local candidate ring is therefore the product of O_U[T]/(T^(p^r)−1), with ψ_p acting by coefficient Frobenius and T↦T^p. Any compatible overorder contains these unramified factor idempotents, so test one factor at a time.

The [cyclotomic pure-top argument](https://github.com/eliottcassidy2000/math/blob/89ffde4ccf97f2a611708dda928f0a6cd11b7dc1/research/cyclotomic-coupled-frobenius-staircase-maximal-order.md) works unchanged over O_U: the cyclotomic shifts remain Eisenstein, the pure top module is killed by ψ_p even with the coefficient automorphism, and the lower projection carries the induced lift. The top projection of the candidate ring is already the entire normalized field order. Thus the same kernel induction proves local maximality, with local index contribution f_U (p^r−1)/(p−1) over Z_p. Arbitrary compatible local orders may be joined to the candidate, preserving the Frobenius congruence, so are contained in it. For r=0 the candidate is already the maximal unramified order. Intersecting these maximal local rings with Q[C_m] recovers exactly Z[C_m].

The exact global normalization index is consequently

    [O_A : Z[C_m]] = ∏_(p^r || m) p^( (m/p^r)(p^r−1)/(p−1) ).

Both the coupling and the index are properties of the original named clock, not consequences of character/cycle spectra alone.

## Stable part and calendar of lost addresses

The rank of ψ_p^j is m/gcd(m,p^j), since on the marked basis its image is exactly the subgroup of multiples of p^j. The stable rank is v and the stabilization time is exactly r. Every mixed-prime address on the stable sheet is acted on by the usual invertible p-clock on C_v. The discarded transient is an additive span of differences of marked addresses mapping to the same stable address, not a new prime factor.

For 21 this yields stable ranks 7 and 3 and normalization index 3^7·7³. For 63, the 3-clock instead has two transient stages with ranks 63→21→7, the 7-clock has stable rank 9, and the index is 3^28·7^9. The model therefore has an actual all-prime gluing and an exact integral defect for these remembered examples; it remains a finite group-ring construction, not Spec Z itself, a geometric shtuka, or a height inequality.

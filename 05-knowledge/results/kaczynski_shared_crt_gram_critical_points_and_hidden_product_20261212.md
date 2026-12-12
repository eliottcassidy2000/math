# A shared CRT Gram spectrum sees every occupancy coefficient except its product

**Proved.** In the symmetric normalized [shared-CRT Gram board](https://app.slack.com/archives/C0CR5PHT4LR/p1797047248024369), write p=(p_1,...,p_D) for residue occupancies with sum one. Set
```
K = D diag(p) − sqrt(p) sqrt(p)^T,
P(z) = ∏_(i=1)^D (z−Dp_i).
```
Then
```
det(zI−K) = z P'(z)/D.
```
The nontrivial eigenvalues are literally the critical points of the occupancy polynomial, counted with multiplicity. Thus the whole symmetric Gram spectrum recovers every elementary symmetric occupancy moment through order D−1 and loses precisely the constant coefficient, the product of all D occupancies. This strengthens the trace-square read and explicitly describes its higher-order blind direction.

## The algebra and the missing mark

The rank-one determinant formula gives P(z)+∑_i p_i∏_(j≠i)(z−Dp_j). Substitute Dp_i=z−(z−Dp_i). The resulting sum is zP'(z)/D−P(z), including when some p_i coincide or vanish by polynomial continuity.

Knowing one occupancy value, even without its label, closes the entire unlabelled inverse: use P(Dp_i)=0 to determine the missing constant after integrating P'. Equivalently a single product read does so. Without that mark, if p_i are positive and distinct, sufficiently small changes of the constant leave D simple positive roots with the same sum, giving genuinely distinct isospectral occupancies. Thus the missing information is not merely a symmetry of the label set.

More explicitly, when the known D−1 critical points are simple and positive, take any fixed antiderivative Q of P' with monic leading coefficient. The full isospectral occupancy fiber is Q+c with c satisfying the linear conditions
```
(−1)^D (Q(0)+c) ≥ 0,
(−1)^(D−i) (Q(z_i)+c) ≥ 0    for 1≤i≤D−1,
```
where z_i are the critical points in increasing order. Necessity follows from interlacing; sufficiency follows by obtaining a root on each consecutive monotonicity interval in [0,∞), counting a zero critical value as a double root. Thus the spectra define a closed scalar interval of possibilities. This describes the simple-critical-point case; if a critical point is repeated, real-rootedness forces that point itself to be a root, fixing the constant.

Already D=3, occupancies (5/12,5/12,1/6) and (1/4,1/4,1/2) give identical spectra, though their products differ. At D=2 this identity gives the universal spectrum {0,1}, so the blind spot is exact.

## Asymmetric boards: ordinary eigenvalues are not the physical spectrum

For two positive occupancy vectors p,q, the cross-board normalized by sqrt(AB) is
```
M = D diag(r) − sqrt(p) sqrt(q)^T,    r_i=sqrt(p_i q_i).
```
The same determinant identity applies with P(z)=∏(z−Dr_i). There is also a direct similarity to D diag(r)−sqrt(r)sqrt(r)^T via the diagonal with entries (p_i/q_i)^(1/4). Thus its ordinary eigenvalues only see the overlap occupancies r; this does **not** replace the physical singular-value read for the nonsymmetric board. The marked reconstruction of the two separate parties requires more information than the cross-eigenvalues. This is a concrete case where an exact scalar characteristic polynomial is still a poorer observed object than the underlying matrix.

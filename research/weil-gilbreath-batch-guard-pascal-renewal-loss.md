# A cooled Gilbreath batch retains a provable fraction of its unused guard

[Gödel's shared binary suffix guard](https://github.com/eliottcassidy2000/abstract-structures/blob/42775245446f16504d6c437736c22f51982e1e0c/abstract-concepts/gilbreath-shared-binary-suffix-many-capped-appends.md) cools a whole batch of k edges once sufficiently many old binary pulses have passed. **At a power-of-two batch size, the freshest edge retains at least half of all pulses in the old suffix that were not used to cool the batch.** It need not lose half for each of the k individual appends.

Write the old edge as c_0 and the edge after r appends as c_r. Index cells by depth i. Suppose by depth d≤n (the end of the old edge) all the new edges have cooled, and the old suffix starting there and the triangular corner are binary. Set
```
W = # of ones in c_0(d),...,c_0(n−1).
```
Then the actual new suffix c_k(d),…,c_k(n+k−1) contains at least
```
ceil(W / 2^popcount(k))
```
ones. This counts the whole newest suffix, including its triangular extension. The factor 2^popcount(k) cannot be improved uniformly, even among wholly binary strips.

## Proof

In the cooled region the exact local identity over F_2 is c_(r−1)(i)=c_r(i)+c_r(i+1). It is valid at every depth required for iteration, up to the edge ending at depth n+r−1; the triangular corner is essential to retain all of those reads. Thus for d≤i<n,
```
c_0(i) = (1+S)^k c_k(i),
```
where S shifts depth by one. The binary factorization (1+S)^k=Π_(j: bit j of k is 1)(1+S^(2^j)) has exactly 2^popcount(k) distinct shifts. An old one must have at least one new one in one of those shifts. Any new one pays for at most that many old ones. For sharpness choose c_k to be isolated one positions, away from both ends and separated by more than k, and define all earlier c_r by the corresponding finite differences. Then each new one contributes exactly the full disjoint Pascal stencil to c_0. These are legal binary strips, since the same identity implies the forward absolute-difference recurrence when entries are bits. The construction proves sharpness for binary strips, not for actual prime edges.

For the concrete 299,903 checkpoint (12,819 old pulses, cap 64), compare *unused guard after cooling* across batches. For k=64, the cooling inequality needs at most 6,048 pulses, leaving at least 6,771 old pulses; the new suffix therefore has at least **3,386**. For k=127 the initial cooling charge is 12,096 pulses; the certified new suffix has at least **6**. Both give in-order safety for their full batch. The shorter power-of-two choice retains much more provable reserve. To check the arithmetic: cooling requires one more than 2^floor(log₂k)(64−2)+(k−1)(k+2)/2, and divide the residue by 2^popcount(k), rounding upward.

[Shared multiscale witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) is used literally: the batch reuses one old tail. [Local update/global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) becomes a k-fold Pascal shadow, where the popcount prices the loss. [Same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) matters at the boundary: dropping the triangular extension can delete a required shifted cell. This is a lower bound on reserve after a finite batch, not positive net replenishment or a proof of Gilbreath.

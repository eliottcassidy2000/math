# The weighted Chapter 15 block has a prime-by-prime integer optimum

[The joint block/cut optimization](https://github.com/eliottcassidy2000/math/blob/5d171237129c06631a36102a620f5350578abbc8/research/gauss-bsd-auxiliary-block-weighted-joint-optimum.md) gives the leading optimal block length (20/49)nq. At fixed prime q there is a more precise result after taking the auxiliary form degree h to infinity. The optimal target is **(20/49)n(q+1)**, not (20/49)nq, and the rounding rule is a harmonic-mean comparison. This is conditional slope accounting at the same interface of the BSD manuscript; the field-test kernel parameters are not changed.

Write L for the positive integral number of shortenings, n for the fixed width, ρ for the normalized precision, and keep the same 49/50 kernel fraction and nK/20 jet threshold. By the existing exact weighted Smith index, the limiting net credit for this prime divided by ρ log q is
```
g_q(L) = a/L − b/L²,      a=49/50,  b=n(q+1)/5.
```
The rounded intercepts in the ideal change this formula by o_h(1) for fixed q and L. Complete the square:
```
g_q(L) = a²/(4b) − b(1/L − a/(2b))².
```
Thus the continuous optimum is L*=2b/a=(20/49)n(q+1), with maximal net contribution
```
(2401 ρ/(2000 n)) · log q/(q+1).
```
For L* between adjacent integers l,l+1, compare 1/L* with the midpoint of 1/l and 1/(l+1). Equivalently choose l when L*≤2l(l+1)/(2l+1), and l+1 otherwise. Only those two integers can maximize. At the selected length the sacrifice in actual net credit is exactly
```
ρ log q · b · (L−L*)² / (L² (L*)²).
```
In particular it is O(ρ log q/[n³(q+1)³]); summed over any finite set of primes this is bounded independently of the set. The already-known leading reciprocal-prime credit therefore has a more precise finite-prime ledger: use 1/(q+1), with only a third-order loss from the integral block. Keeping the earlier n q scale loses another second-order contribution (which is summable and does not change the divergent term).

At L* the limiting degree occupancy of the chosen Φ intercept is exactly 49/100 for every q, since (q+1)V/h tends to (q+1)n/(5L). Rounding L keeps strict degree slack on all sufficiently large primes. One can select the finite prime set, choose these integer lengths, and only then take h and the remaining arithmetic parameters in the order used in the existing analysis. This does not certify any additional arithmetic transfer, a different kernel fraction, or an independent BSD proof.

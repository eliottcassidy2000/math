# Exact primary cutoff from a reversed-link reciprocal

[Euler's adaptive stopping rule](https://github.com/eliottcassidy2000/math/blob/63506b5a3835f0494fc73dbcc6105451e17fecc6/research/euler-project11-adaptive-minimal-primary-depth.md) reads one extra layer to certify the true nilpotence index. When the local monic link is already available, there is a direct formula. It reveals an additional obstruction: even the full coefficient valuation profile does not determine the necessary depth.

Work over B=Z/p^d. Let h(z)=z^r+a_1 z^(r−1)+⋯+a_r be monic primary, with every a_j divisible by p. Put H(t)=1+a_1t+⋯+a_rt^r. Its reciprocal in B[t] is the finite polynomial
```
J(t)=Σ_(k=0)^(d−1)(1−H(t))^k .
```
Then the exact least exponent q* with z^q* in (h) is
```
q* = r + deg J.
```
Indeed no monomial of degree <r is divisible by a monic polynomial of degree r. For q≥r, a putative quotient z^q/h must be monic of degree q−r (this is valid over B since h is monic). Its reversal must multiply H to 1, so must be J of degree at most q−r. Conversely, if J has that degree bound, reversing with padding to degree q−r produces the required monic quotient. The constant term of J is 1, so the degree is always defined. This computes the cutoff without checking consecutive containments. As a replay, 1,536 short cases at p=2,3,5 agree with direct companion reduction.

## Valuation envelope versus actual cancellation

If e_j=v_p(a_j) for a_j nonzero mod p^d, then
```
q* ≤ r + max{ Σ j k_j : k_j≥0 integers, Σ e_j k_j<d }.
```
All higher terms in the geometric sum individually have valuation ≥d. However this is a packing bound, not always equality, because different allocations may cancel in the same coefficient. If a single index j achieves the maximal ratio j/e_j and e_j divides d−1, the maximizing allocation is unique and the bound is attained: only repeats of that index can reach the ratio bound, and the top coefficient is a signed pure power.

There is a particularly transparent family. Suppose H(t)=V(p^e t) with V(0)=1 and the degree-r coefficient of V a unit. Write b_n=[t^n](1/V(t)), and n_0=floor((d−1)/e). Then
```
q* = r + max{0≤n≤n_0 : b_n≠0 mod p^(d−en)}.
```
The tail correction is at most r−1, since in the mod-p recurrence for b_n no r consecutive coefficients vanish: the last coefficient of V is a unit, so a zero run could be propagated backward to b_0=1. When b_(n_0) is a unit the packing bound is exact.

For instance at p=5,d=3, the two links z²+5z+25 and z²+5z+50 have identical coefficient valuations (0,1,2). Their reciprocal coefficient at t² is 25−25=0 and 25−50=−25, respectively. All terms of higher degree die modulo 125. Thus their exact cutoffs are **3 and 4**. A Newton-polygon or valuation-only selector cannot distinguish them; the named cancellation coefficient does.

This is a result over a supplied ordinary monic primary frame, not a construction of such a frame in Witt or geometric gluing.

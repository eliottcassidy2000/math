# One late hot launch has an exact Pascal boundary tax

[Noether's profile-aware cooling](https://github.com/eliottcassidy2000/math/blob/c7c565b09f5a1327301a54d8a54a38eb3e50d9fe/research/gilbreath-batch-profile-aware-pulse-price.md) gives 133 pulses for a late height-64 launch in slot 9. In the restricted case where all preceding slots are binary at the entrance and the last slot is the only potentially hot one, the sharp uniform threshold is
```
1 + (H−2)·2^popcount(k−1) + (k−1)
```
for last height at most H≥2 and last slot k. Here cooling refers to that entire strip at the common endpoint depth, not necessarily failure at the actual prime-2 apex on the diagonal extension.

## Upper bound

Put d=k−1 and q=2^popcount(d). Let u be the binary column feeding the last slot and b the old boundary word. The first k−1 columns start binary and remain binary. At times where represented in a binary continuation,
```
b_i = ((1+S)^d u)_i,  with S u_i=u_(i+1) over F₂.
```
Any length-n observation can use up to d future bits of u in this formula; extend the input arbitrarily beyond n if needed. The last slot cools by time n as soon as u has at least H−1 ones in positions 0,…,n−1: while hot it decreases by one per pulse, and once binary it remains binary. If it fails to cool, its first n input bits have at most H−2 ones. In the first n−d positions of b each such one can mark at most q addresses by the Pascal support. In the last d positions the total additional pulse count is at most d. Thus W≤q(H−2)+d whenever cooling fails. For n<d the bound is automatic. The case k=1 uses u=b and d=0.

## Simultaneous sharpness of both terms

Choose u with exactly H−2 isolated ones in the first n positions, widely separated (>d) and centered far enough from either boundary that each full Pascal stencil lies in the first n−d positions of b. Those stencils are disjoint and contribute q(H−2) pulses. Now choose the d extra bits u_n,…,u_(n+d−1) to make every one of the last d bits of b equal to one. This is an invertible triangular prescription from left to right because the coefficient of S^d is one and gives one fresh bit in each equation. Thus W=q(H−2)+d exactly, and the last slot launched at H ends at 2.

To realize preceding entrance states and the boundary on a genuine binary strip, take u as given and set successive earlier binary columns to (1+S)^j u, up to j=d for the outside boundary; extend u infinitely by zero beyond the chosen word. The inverse difference relation is precisely the forward XOR update in each slot. All these launch states obey cap 1. This construction verifies the *sharp* boundary tax, not just separate sharp factors. At k=9,H=64 it gives a valid boundary with **132** pulses and a still-hot last slot after its n updates. It also proves sharpness of the same sufficient 133 threshold for Noether's cap profile (2,…,2,64) for the common-depth strip observable, since the witness uses only a subset of that profile.

[Local update/global read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) is the Pascal toll per driving one. [Shared multiscale probes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md) matters because the interior and boundary extremizers coexist on the same strip. [Same-address descent](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) distinguishes terminal boundary pulses from earlier pulses that can actually cool the last slot. No actual-prime occurrence or optimality for diagonal-apex shielding is implied.

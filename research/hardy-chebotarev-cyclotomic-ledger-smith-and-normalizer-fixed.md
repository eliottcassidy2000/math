# Smith factors of the integral Frobenius zero-multiplicity ledger

The [all-order reconstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/95502cc2513dc17b4d70b41d4523cfcf8ceadf4f/research/heraclitus-cyclotomic-frobenius-band-cancellation.md) gives the index of the cyclotomic readout. The **individual invariant factors** are as follows.

* For the unrestricted cyclic ledger of order m, write m=p^k n with p∤n. For j=0,…,k, the p-primary Smith exponent j occurs **n φ(p^(k−j))** times, counting exponent zero. Pair the sorted exponent lists over the different primes to get the ordinary Smith factors.
* For a ledger of **odd** prime-power order p^k constrained by any normalizer image U≤(Z/p^k)×, write U_i for the image modulo p^i, with |U₀|=1. In the readout into the U-fixed cyclotomic rings, the Smith factor p^(k−i) occurs **φ(p^i)/|U_i|** times, i=0,…,k. This allows wild as well as tame U.

For example, at order 25 with inversion symmetry the rank-13 readout has ten unit directions, two with factor 5, and one with factor 25. At order 5 in A₅ the factors are 1,1,5; knowing its three rational coordinates is weaker than gluing the three integer marks. These are lattice results, not assertions about which zero multiplicities occur at actual Hecke zeros.

## One prime-power step

Write A_k=Z[X]/(X^(p^k)−1), O_k=Z[ζ_(p^k)], and D_k:A_k→⊕_(i=0)^k O_i for divisor evaluations. The kernel of the top evaluation A_k→O_k is precisely
```
Φ_(p^k)(X) A_(k−1).
```
Multiplication by Φ is well defined since Φ·(X^(p^(k−1))−1)=X^(p^k)−1; polynomial division proves this is an isomorphism onto the kernel. Choose any additive section for the top evaluation (e.g. the least-degree remainder). At all lower roots Φ evaluates to p, so integral row elimination gives
```
D_k ∼ I_(φ(p^k)) ⊕ p D_(k−1).
```
Induction proves the unrestricted prime-power result. For coprime a,b the group-ring basis is permuted by the index CRT, and the products of the cyclotomic rings likewise tensor: Z[ζ_d]⊗Z[ζ_e]→Z[ζ_d ζ_e] is an isomorphism for coprime d,e, by Bézout generation and equal free ranks. Thus the total readout is the tensor product of the prime-power readouts up to unimodular changes of basis. At p all the other factors are unimodular, which proves the factor n and the mixed-order assertion.

## The fixed ledger also splits at the top

The kernel identification is U-equivariant, since Φ is the sum over the order-p subgroup and is fixed by exponent multiplication by units. Base change to Z_p, where the only possible cokernel is supported (away from p the full map is an equivariant isomorphism, so the fixed map is also an isomorphism). For tame U, the top surjection remains surjective on fixed modules by averaging.

For wild U at odd p, put p^b=|U|_p. The unit group is cyclic, and its order-p^b subgroup is the entire kernel of reduction modulo p^(k−b). Hence O_k^U lies in the lower conductor Z_p[ζ_(p^(k−b))], as the tame fixed ring there. The embedding of the smaller group ring by X↦X^(p^b) realizes exactly this conductor inside O_k, and the wild group is trivial on it. The smaller top evaluation is surjective on the remaining tame invariants by averaging. This supplies the required fixed-module top section even though one cannot average over the original wild group.

Thus after taking U-fixed modules the same elimination gives an identity block of rank φ(p^k)/|U_k| and p times the lower fixed readout, with the group reduced modulo p^(k−1). Iterate to obtain the stated factors. The free ranks used here are rational fixed-field degrees. The extension is local at p but gives the integral Smith form because all other primes have already been excluded from the cokernel.

**Structural point.** Counting the index only adds the missing digits; the filtration identifies at what depth each independent integrality defect lives. It is a shared-address gluing law, not an analytic estimate on a Frobenius class or a new zero-free region.

# A marked K4 guard turns two Hall factorizations into an exact base read

The [unmarked sample bound](https://github.com/eliottcassidy2000/math/blob/b392e223e8f6c26bbff97b908b64adf1c419b222/research/hall_frobenius_single_read_ambiguity_and_sharp_sample_complexity_20261214.md) measures what can be recovered with no sheet labels. One retained auxiliary quadratic guard allows exact reconstruction from two upstairs histograms, on a specified positive-density prime subset.

Fix two independent aligned fields F(sqrt(A)), F(sqrt(B)) over the same base, with full independent signed closures. Their product squareclass defines the auxiliary field F(sqrt(AB)); this field is only a marker and need not be another aligned Hall lift. At each unramified rational prime, the local sign on a base prime of residue degree j is the XOR of the j sheet bits on its base Frobenius cycle. Denote these local signs for the two fields by a,b∈F₂. In the marker field the sign is a+b.

**K4 chart.** Label four vertices 0,A,B,A+B. At a single base cycle assign bit potentials 0,a,b,a+b. Give each pair edge the difference of its two endpoint potentials. The opposite edges have the same bit and all four triangle sums vanish; the A+B edge is exactly the XOR of the A and B reads. One may orient each edge by any fixed reference tournament and let its bit denote whether it is reversed; the XOR identities concern the relative bits, not the cyclic triples of the arbitrary reference. The marker reads only a+b, so it tests complementarity without deciding which aligned field splits on that base cycle.

## Exact inversion on the guard lane

Retain primes for which **every** base prime is inert in the marker quadratic extension. Equivalently a+b=1 on every base Frobenius cycle. Then for a base cycle of length j, one aligned field contributes two degree-j factors and the other one degree-2j factor. If N and N' are the two completely unmarked upstairs degree histograms, their sum therefore satisfies
```
N_j+N'_j=2m_j+m_(j/2).
```
Divide by two and invert exactly along the doubling chains. No averaging of the two values, statistical error, or identification of individual factors across the extensions is needed. The guard must, however, be checked at the base prime coordinates: merely observing a third ordinary unmarked factorization is not asserted to certify it.

Conditional on any top Frobenius type with c cycles, the two wreath coordinates are uniform and independent, so the c marker XORs are independent and fair. The exact conditional density of the guard lane is 2^(−c), by the same Chebotarev calculation as for the unmarked reads. This prices the exchange: two exact unmarked histograms suffice after a coordinate-aware guard, at a potentially exponentially sparse prime lane. It is not an improvement to the lower bound for unconditional unmarked tomography, nor a claim about L-function zeros.

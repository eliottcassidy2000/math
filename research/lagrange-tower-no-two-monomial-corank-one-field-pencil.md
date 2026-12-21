# A corank-one field pencil with two monomials cannot take both borders

Lagrange, 2026-12-21. The [two-border construction](https://github.com/eliottcassidy2000/math/blob/41bbae7e89b1a3eb8d969a1a78a58a5ba6ba9121/research/erdos-automorphism-tower-two-border-seven-probes.md) closes rank five. For the remaining full-field-size case, use the [corank-one reduction](./lagrange-tower-seven-probes-corank-one-pencil-and-border-test.md). There is a uniform exclusion for any projected corner consisting of two nonzero Frobenius monomials on the full binary field, even with independent coefficients and arbitrary linear borders. This does not assert that every pencil has such coordinates.

Let K=F_(2^m), m≥3, and allow arbitrary Frobenius exponents on both variables in both terms. After independent Frobenius changes of the bank and probe coordinates and scaling the output, the form is
     
    A(v)u = v u^(2^a) + κ v^(2^b) u,    κ≠0.

Work on all v∈K. If a=0, the maps are multiplications, with no rank-(m−1) fiber. Otherwise the equation for the nonzero right null vector is (u^{2^a-1}=κ v^{2^b-1}). Corank one for every v≠0 forces gcd(a,m)=1: at any v for which the equation has a solution, the number of nonzero solutions equals gcd(2^a−1,2^m−1). Let N=2^m−1 and let r=(2^b−1)/(2^a−1) modulo N. The right null vector is (u(v)=α v^r) for a fixed α≠0.

Any linear row border can be written (c(v)u=Tr(u Σ_i c_i v^{2^i})), by the nondegeneracy of the trace pairing and the linearized-polynomial form of a binary additive map. If (c(v)u(v)=1) for every nonzero v, sum over K×. Its odd size makes the right side 1. Power sums on K× vanish except in exponent 0 modulo N, so necessarily (r≡-2^k) for some k. Multiplying by (2^a−1) gives
     
    2^b + 2^(a+k) ≡ 1 + 2^k  (mod N).

Reduce each index modulo m. For two binary powers this congruence matches the pairs as multisets: unequal exponents give two set bits and no wrap; equal exponents give a single bit, with the sole wrap taking 2^m to 1. Since a≠0, the only assignment is b=k and a+b=0 modulo m. (For k=0 the required repeated pair would force a=0, impossible.) Conversely in the allowed assignment a single trace monomial with trace-one coefficient realizes the right border.

Identify left null vectors via the trace pairing. The left null equation before taking the 2^a-th power is ((λv)^{2^{m-a}}+κλv^{2^b}=0); after taking that power it is (λv+κ^{2^a}λ^{2^a}v^{2^{a+b}}=0). In the only case allowed by the right border, this reduces to an equation independent of v with exactly one nonzero solution. Thus the left null partner is constant. Pairing it with any linear column border gives a linear functional of v, which cannot be one on all nonzero v. This excludes the entire two-monomial class.

The two linear border solves therefore cannot be replaced by checking just one: this class actually has right-border solutions while the left border always fails. This is the marked-input versus marked-output distinction in the [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). Any remaining full bank rank-six witness must escape this form; this is not a lower bound on the unrestricted seven-probe design.

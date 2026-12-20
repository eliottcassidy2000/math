# Phase circuits hide one mixed digit from every proper subbank

[The pooled-versus-multiplied phase formula](https://github.com/eliottcassidy2000/math/blob/6ca92d1f8a8563a72d65acc9cec03aa3aafb8d72/research/hadamard-bsd-phase-order-pooling-mixed-gluing-defect.md) yields an obstruction of arbitrarily high order, not just a failure of two marginal spectra.

Work over an unramified ring with residue-field dimension at least r over F_p, r≥3. Choose independent residues e_1,…,e_r. Compare two banks of r labelled one-dimensional phase spaces:
- independent: the lines through e_1,…,e_r;
- circuit: the lines through e_1,…,e_(r−1), and through e_1+…+e_(r−1).

For every proper subbank of k lines, both arrangements have the same pooled relative Smith spectrum and the same generated relative Smith spectrum, at every jet width t. In fact even the full pooled spectra agree. Yet at t=p^r+1 the full generated circuit bank misses exactly **one p-digit** relative to the full generated independent bank.

Proof: all the lines are distinct, so the union of any k lines has size 1+k(p−1). Every proper subset of circuit generators is independent: if the last generator is present, at least one of its independent coordinates is absent from the others. Hence any proper generated bank has p^k phases in both configurations. By exponential addition multiplication corresponds to taking the span, while pooling corresponds to the union. The [Hermite factorial spectrum](https://github.com/eliottcassidy2000/math/blob/28b5416418b5003dea928f7f96c4c20fe14f5fa5/research/bsd-phase-bank-hermite-factorial-smith-spectrum.md) depends only on the number N of distinct phases and has exponents v_p(floor(n/N)!), n=0,…,t−1. The full generated sizes are p^(r−1) and p^r respectively. Both spectra are zero through t=p^r; exactly one exponent becomes 1 at t=p^r+1 for the circuit bank. The next extra digit is thus not part of any proper-subbank spectrum. This comparison is of spectra, not an assertion that the embedded proper sublattices are identical.

At p=2 and r=3 this is the distinction between (a,b,c) independent and (a,b,a+b): three singleton reads and all three two-bank Smith reports fail to distinguish the examples, yet at **nine jets** the complete products differ by one digit. The first relation belongs to the whole triple. This is a precise finite version of the older tournament principle of keeping the named mixed direction instead of combining separate marginals. It applies only to the ordinary phase orders, not to the proposed mixed-family arithmetic transfer.

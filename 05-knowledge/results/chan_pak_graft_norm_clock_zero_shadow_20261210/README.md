# A norm shadow certifies exact zero holes; three smaller clocks still join the graft

Use the [S225 four-vertex graft](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session225_graft_recovery_20261108/PROOF.md) and the literal transitive three-vertex seed x=(1,0,4,1). Appending **131, 433 and 563**, in that order, to [Cauchy's fourteen-clock bank](https://github.com/eliottcassidy2000/math/commit/724107017dde75e1814b0a2d2629bde34852393c) gives one literal strong family covering **17 simultaneous prime-power clocks** (odd at 2). Unlike the large-coset estimates, the three new phases use short witnessed searches within each class; none requires enumerating the full state orbit. A different readout explains why nearby clock attempts fail: the zero target can drop from a full two-dimensional hyperplane to a single relative-field line on a norm-neutral phase.

## Three regular clock joins by bounded positive witnesses

Let t be the multiplicative order of the graft matrix K mod p. Let g contain the full part of t supported on all prime factors of previous time periods and all measured primes. This is a conservative bound for every old time progression, no matter how much higher-digit precision is imposed. The p-adic lift needs a nonzero next-digit slope, computed as first row of (K^t−I)/p applied to the state mod p. For each a in 0,…,g−1, follow the class j=a+g s by repeated multiplication by \(K^g\), stopping once each residue has a regular witness.

| appended p | full period t | phase overlap g | maximum number of tried depths per phase |
|---:|---:|---:|---:|
| 131 | 147,249,960 | 1,560 | 1,597 |
| 433 | 1,952,895,840 | 3,360 | 5,877 |
| 563 | 16,744,891,160 | 11,240 | 7,943 |

These are positive witness tables: success does not require that later phases also work. The verification uses square-and-multiply to find t, removes prime factors exactly, computes the derivative modulo p², and checks that p is absent from every older period factor bank. Since all earlier overlap moduli divide g, the regular phase can be chosen in the previously imposed time class. For higher requested digits the unit-slope lifting gives a progression of modulus t p^(e−1), whose p-power part is coprime to earlier time constraints, so the generalized CRT completes the inductive join. The first few tested steps represent actual tournament counts by the literal graft theorem; the statement is not a proof of exact prescribed integer counts.

## The quadratic-subfield norm obstruction

Let p be odd, \(F=\mathbb F_{p^4}\), \(E=\mathbb F_{p^2}\), and put
\[
T=\{x\in F^\times:N_{F/E}(x)\in\mathbb F_p^\times\},\qquad
W=\{d\in E:\operatorname{Tr}_{E/\mathbb F_p}(d)=0\}.
\]
The key exact identity is
\[
T\cap\{\operatorname{Tr}_{F/\mathbb F_p}(x)=0\}=W^\times.
\]
Indeed put u=Tr_{F/E}(x), v=N_{F/E}(x). Trace zero says u^p=−u, so u²∈F_p. By hypothesis v∈F_p too. The discriminant u²−4v lies in F_p, hence is a square in E. Thus \(X^2-uX+v\) splits over E; its root x belongs to E. In that case u=2x and trace zero is exactly x∈W. Conversely all nonzero x∈W have x²∈F_p^\times and trace zero.

When the quartic is irreducible, identify the K orbit with powers of α in F. Write its scalar output on a fixed seed as \(\operatorname{Tr}_{F/\mathbb F_p}(\mu \alpha^j)\). For compatible phase j=a mod g, the orbit of that trace variable is \(uH=\mu\alpha^a\langle\alpha^g\rangle\), and H has size M=t/g. If \(M\mid (p-1)(p^2+1)\) and \(N_{F/E}(u)\in\mathbb F_p^\times\), this whole phase belongs to T. For any nonzero d∈W, a zero exists if and only if \(d/u\in H\,\mathbb F_p^\times\), or equivalently
\[
(d/u)^{\operatorname{lcm}(M,p-1)}=1.
\]
**The exponent is lcm, not M** unless H contains all base scalars. There are exactly \(|H\cap\mathbb F_p^\times|\) zero-readout phase points if the test passes; they are one scalar orbit, and the derivative, a second linear form, is either zero on all or nonzero on all. Among all T/H cosets, the exact fraction seeing an output zero is \((M/\gcd(M,p-1))/(p^2+1)\).

### Explicit exact rejections

Use the polynomial basis for the graft characteristic polynomial \(X^4-27X^3-37X^2+31X-8\). In that basis the trace multiplier μ is recovered by the four equations \(\operatorname{Tr}(\mu\alpha^i)=h_i\) for i=0,…,3 (the trace pairing with a basis is nonsingular). Two phase calculations are:

| p | t | g | a | norm of μ α^a | fraction of T/H cosets with zero |
|---:|---:|---:|---:|---:|---:|
| 383 | 21517662720 | 7680 | 232 | 342 | 1/10 |
| 479 | 17547724160 | 640 | 118 | 73 | 1/2 |

In both cases the lcm membership test fails, so the output zero is impossible throughout the full phase, not just absent from the bounded witness search. The field replay checks the norms, the relative trace-zero vector \(d\), and the lcm power. These rejections are for the indicated phase constraints and seed, **not** for every compatible old target or for another seed. They show why a shallow missing-zero scan need not be a coupon-collector accident.

The field-with-one-element analogy here has a precise restricted version: in the quotient by scalar relabeling, the norm-neutral trace-zero locus is not an entire projective plane but one point. Conversely, that point is restored to a whole base-scalar line when labels are kept. Neither projection sees a height selector by itself.

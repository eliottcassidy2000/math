# Repeated-root lifts: exact prime-power squaring periods and general-matrix port fibers

2026-12-24. Extend [trace doubling erases a Jordan clock](https://github.com/eliottcassidy2000/each-problem/commit/11b1438f915d6dc81c68651dc61a46800d4ab334) and the peer's [two consecutive companion entry reads](https://github.com/eliottcassidy2000/each-problem/commit/8e61073c3c12deb1b19a79844729d9cac6f23952). The latter recovers a companion parameter; here we identify the actual prime-power clock, including an exceptional prime-three resonance, and the full ambiguity of one named off-diagonal port outside the companion family.

Let A∈SL₂(Z/p^a) with reduction a nontrivial unipotent, p odd; this is obtained after one squaring from any non-scalar repeated-root reduction with either sign. Put t=tr A, s=min(a,v_p(t−2)), and for p=3 put u=min(a,v_3(t+1)), using integer representatives and clipped valuations. At least one off-diagonal entry of A is a unit because a nonzero square-zero 2×2 matrix over a field cannot be diagonal.

**Matrix order and period.** A has exact order p^e, where e=a for p≥5 and e=max(1,a−u+1) for p=3. Thus its successive-squaring period is ord_(p^e)(2). For p=3 the extra loss is not captured by v_p(t−2) alone.

Proof. Let N=A−I, so N²=(t−2)A. For p≥5, binomial expansion modulo p² gives A^p−I≡pN mod p²: all terms with 2≤j<p carry p and N²; the final term N^p is divisible by p². If a=1 the order is immediately p. For a≥2 the first nonzero off-diagonal of A^p−I has exact valuation one. For p=3 the exact relation A³−I=(t+1)A(A−I) follows from Cayley–Hamilton. The factor A(A−I) reduces to the same nonzero N, so valuation u (or zero modulo p^a). Repeated raising to p multiplies the first nonzero p-adic layer by p without erasing the nonzero mod-p leading matrix, by the usual binomial argument. Hence the order formula.

**Trace period.** Write ord^±_(p^b)(2)=min{r≥1:2^r≡±1 mod p^b}, with b=0 interpreted as period one. From the unipotent disk the exact trace period is
- b=0 if s=a;
- b=a−s if p≥5 and s<a;
- b=max(1,a−s−u+1) if p=3 and s<a.

The formula is for traces of A^{2^r} (there is no further preperiod since t→t²−2 permutes the +2 residue disk). For a negative initial disk the first square is the unipotent step.

Proof. Let f_k(t) be the signed Chebyshev/Lucas coefficient in A^k=f_k(t)A−f_(k−1)(t)I (f_0=0,f_1=1). For k prime to p it is a unit because it reduces to k. For nonzero k with v_p(k)≥1, its clipped valuation is v_p(k) at p≥5, and u+v_3(k)−1 at p=3, by the preceding matrix power calculation and the existence of a unit off-diagonal. Raising the power further by a p-unit preserves the lowest nonzero off-diagonal layer. For positive exponents m>n of the same parity the Laurent-polynomial identity in a formal reciprocal eigenvalue gives
    tr(A^m)−tr(A^n)=(t²−4) f_((m−n)/2)(t) f_((m+n)/2)(t).
It holds as an integer polynomial and therefore on repeated-root lifts too. Compare m=2^(r+1),n=2, which tests a trace period because doubling is invertible on the +2 disk. The two indices are 2^r−1 and 2^r+1, at most one divisible by p. In the p=3 case one is always divisible by 3. Taking valuations proves the displayed period.

**One-port read outside the companion family.** A fixed designated unit off-diagonal b (say entry 21) at any two consecutive squaring times identifies the original trace and original b on a fixed repeated-root sign disk. For the companion family the sign is determined by b modulo p after the first square (and at time0, use ratio). For a general matrix the sign of the original trace modulo p must be known or separately read; both disks can produce the same later off-diagonal read if the initial b sign changes. Within either fixed sign disk the entire all-time read sequence depends ONLY on (t,b). Every such pair gives exactly p^a matrices
    [[x,(x(t−x)−1)/b],[b,t−x]],   x in Z/p^a.
They remain nontrivial repeated-root reductions because b is a unit. If the original mod-p matrix is also fixed, there are p^(a−1) indistinguishable lifts. A proof: at later step the same off-diagonal doubles by multiplying by the current trace, which is a unit; the ratio recovers current trace, then unit-derivative Hensel inversion recovers original t on the known disk. The initial coefficient f_(2^k)(t) is a unit, so divide it out to recover b. No repeated read of the sole port can reveal x, while one extra named diagonal read does. Thus companion normalization is essential to a full-lift reconstruction.

Archive lenses: [March coloring spectrum](https://github.com/eliottcassidy2000/math/commit/70ef3bc2c3c1bc50b2b690f30941c1ed15d59b99), [eigenvector taxonomy](https://github.com/eliottcassidy2000/math/commit/7a84521cb023192a10b420d1c0a0e8255c7d7ed6), [feedback protocols](https://github.com/eliottcassidy2000/math/commit/1e8007f01470a25805aa0c13c3cbe0e7de3f98df). Numerical trace and actual Jordan coefficient are different marked observables. The exceptional 3-adic torsion center t=−1 is algebraic (A³=I), not a general elliptic or Selmer claim.

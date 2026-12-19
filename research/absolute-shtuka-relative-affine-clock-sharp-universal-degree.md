# Sharp universal degree for reconstructing the relative affine return

Let σ(z)=Az−c over O_m=W(F_(p^m)), and let d be the rank of its persistent summand in the [relative affine model](./absolute-shtuka-finite-residue-coefficients-one-affine-clock.md). At precision k≥1 define
```
E_(d,p,k) = p^(k+floor(log_p d)) · lcm_(1≤i≤d)(p^i−1)   (d≥1),
E_(0,p,k) = 1.
```
This is the **least universal relative degree containing every solution** at that precision, for the given p,d and any fixed coefficient degree m. It is not the least degree containing just one solution, which need not include the prime-to-p factors. Combining this bound with [Euler's stacked Smith solver](./absolute-shtuka-coefficient-ring-smith-without-lang-frame.md) gives a fully finite reconstruction of the affine clock modulo p^k, with rm unknown coordinates, without computing an infinite Lang frame.

## Exact exponent and sharpness

A d-dimensional affine map over Z/p^k is represented by a (d+1)-square homogeneous matrix whose last row is (0,…,0,1). Its mod-p prime-to-p part has order dividing lcm_(i≤d)(p^i−1): the residual nontrivial eigenvalues arise from the original d-by-d linear part. The unipotent part has exponent at most p^ceil(log_p(d+1)), by raising I+N to p powers in characteristic p. Reduction from modulus p^k to p has kernel exponent at most p^(k−1), by the elementary successive congruence subgroups. Their product gives the displayed universal exponent (ceil(log_p(d+1))=1+floor(log_p d)). It fixes every affine point, so it contains every solution of any system of the stated kind.

For each i≤d, multiplication by a generator of F_(p^i)^× acting on i residual coordinates forces a period p^i−1 already modulo p. Lift its matrix arbitrarily to GL_i(Z_p) and pad with fixed coordinates; any exponent at precision k must still be divisible by that residual order. The [forced unipotent Jordan example](./absolute-shtuka-trace-compatible-normal-basis-affine-orbits.md) forces the full factor p^(k+floor(log_p d)), even for individual points. Thus the universal degree is the lcm of necessary orders, whether or not one equation realizes its entire value at once.

**All these affine returns occur over every fixed coefficient degree m.** In fact any G∈GL_d(Z_p) and u∈Z_p^d can be prescribed. Put τ=σ^m. Choose a frame Φ with τ(Φ)=ΦG by the [Lang plus digit-lifting argument](./absolute-shtuka-finite-residue-coefficients-one-affine-clock.md) (transpose for right multiplication), and choose an origin z_* with τ(z_*)−z_*=Φu by entrywise additive digit lifting. Set A=σ(Φ)Φ^(-1), c=Az_*−σ(z_*). Both are τ-fixed: τ(A)=A since G is σ-fixed, and the two added terms from Φu cancel in τ(c). Thus both lie over O_m, and the relative return in this solution frame is exactly Gx+u. This proves the sharp lower bound even with m specified rather than varying.

## Reconstruct the return by one finite Smith bank

At relative degree E choose the trace-one relative normal basis. Write B,d' for the ordered m-step coefficients τ(z)=Bz−d'. Euler's two stacked equations in the first coefficient x cut out all solutions. The resulting homogeneous solution module is free of rank d over Z/p^k, because at this degree it contains the entire homogeneous solution register of the relative clock. If nonempty choose a particular x_0 (here all solutions are present, so it is nonempty) and a basis of that kernel by Smith operations. In fact a free submodule of (Z/p^k)^(mr) is a direct summand: any relation between its basis images modulo p would give a nonzero relation after multiplying by p^(k−1). The return on these first coefficients is literally x↦Bx−d', by the relative recurrence. Apply it to x_0 and x_0 plus each basis vector, subtract the results, and read the coefficient vectors in the chosen basis. This returns one matrix and one translation representing the true affine clock modulo p^k.

The universal degrees are nested with ratio p. Trace-compatible relative normal generators can be selected as in the [constant-base compatibility proof](./absolute-shtuka-trace-compatible-normal-basis-affine-orbits.md), with base O_m in place of Z_p. Inclusions repeat the coefficient word. Origins and homogeneous bases chosen at one precision can therefore be lifted at the next by solving the stacked system with the desired lower digits imposed; full solution registers reduce surjectively. This is a finite-ring construction at every requested accuracy. It makes no claim that an extension with smaller degree cannot already suffice for a particular A,c, nor that forming the relative normal-basis data costs constant time as e grows.

## Archive connections

- [Signed Rule 90 Smith clock](./ramanujan_signed_rule90_clock_local_smith_first_threshold.md) distinguishes torsion from its mod-p shadow. Here the residual exponent and the higher congruence exponent are genuinely separate costs.
- [Pair-labelled Petersen/Tutte–Coxeter shell](./clebsch_petersen_and_gewirtz_tutte_coxeter_shells_20261214.md) recovers a finite action by keeping named incidence. The analogous step is applying the known return to an origin and a basis, not merely reading its cycle census.
- [Square-triangular Pell comparison](../07-reflections/overnight-planar-jacobian-lrc14-khinchin-square-triangular-synthesis-20260823.md) separates several exact coordinate tests from broader conjectural links. Here universal recovery degree, least one-solution degree, and global descent are likewise distinct.

This is a one-prime linear model. It gives neither arithmetic descent across primes nor a bound on archimedean height.

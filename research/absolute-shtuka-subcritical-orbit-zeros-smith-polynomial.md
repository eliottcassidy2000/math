# The subcritical orbit zeros are a Smith polynomial

The [growing critical zero window](./absolute-shtuka-critical-zero-lattice-growing-window.md) gives zeros near the critical inverse-period weight b. There is also an explicit classification away from that window, on its subcritical side. It uses only the finite Smith depths of the affine defect, not the tame periods. Moreover those depths force a **zero-free band just to the left of the critical region, uniformly over all imaginary phases**.

Use the same local assumptions: the near-identity affine defect Q has an integral zero, nonzero linear rank b, and finite Smith valuations s_1,…,s_b on its image directions. Write z=(γ−b)log p, w for the defect valuation of a Haar point, u p^s for the small-modulus full order, and F_k(z)=u^γ p^[γ(s+k)] E[P_k^(−γ)]. Let
```
a_w = p^(bw) Pr(W=w),   a_(−1)=0,
G_w = p^[Σ_i min(w,s_i)],   q_w = #{i:s_i≤w}.
```
The exact Smith shell law gives a_w=G_w(1−p^(−q_w)). This eventually equals the bulk coefficient A. Define the nonzero polynomial
```
P(t)=Σ_(w≥0) (a_w−a_(w−1)) t^w.
```
The sum stops at the largest Smith valuation. Then uniformly in every closed real substrip of Re(z)<0, **with no bound on Im(z)**,
```
F_k(z) = P(e^z)/(1−e^z) + O(poly(k)e^(−c k)).
```
In particular every nonzero root t of P gives a vertical lattice of limiting zeros at z=log(t)+2πij, with its multiplicity. Each sufficiently small disk about one of these points contains exactly that many zeros for all large k, simultaneously for every j. On any fixed closed subcritical strip there are no other zeros outside such disks. A root at t=0 does not give a finite z.

**Proof of the limit.** For W=w<k, ignoring missing tame factors gives exactly a_w e^(zw). Its tail after k is exponentially small on a fixed subcritical strip. Periods dividing the small base order contribute O(exp(k Re z)). For a nonempty missing tame subset of dimension d_I and defect rank r_I≤d_I, the scaled omitted part is bounded by a constant times Σ_(w<k) p^(−d_I k+r_I w) exp(w Re z), plus finitely many exponentially small shells. Its exponential decay follows by testing both endpoints of the exponent in w. The constants are independent of Im z: powers of all positive bases have modulus depending only on Re z. Finally Σ a_w t^w=P(t)/(1−t). Use Rouché with the uniform error on disjoint logarithm disks. Compactness in one imaginary period of the *limiting* function gives the simultaneous exclusion outside the disks; the finite sum itself need not have that imaginary period.

## Why the numerator cannot vanish on its critical circle

The sequence a_w is nondecreasing. Once positive, it grows by at least p per step until it first stabilizes, because G grows by at least p and the multiplier 1−p^(−q_w) cannot decrease. Thus its increments are nonnegative and nondecreasing. If the polynomial has more than one nonzero term, the final increment is strictly greater than the preceding one: at the final Smith height the multiplier also strictly increases. If there is only one term the conclusion below is immediate.

Let P(t)=Σ c_i t^i have last degree D. In (1−t)P(t), the coefficients up to degree D are nonnegative and sum to c_D, and the last term is −c_D t^(D+1). This excludes roots with |t|>1 by the strict triangle inequality in size. At |t|=1, equality would require every nonzero lower term to share the phase t^(D+1). Since c_D−c_(D−1)>0, the degree-D term forces t=1, where P is positive. So **every nonzero root of the Smith polynomial lies strictly inside the unit circle**. In particular the numerator H of the [endpoint zero equation](./absolute-shtuka-critical-window-complex-zero-lattice.md) cannot cause a singular phase on the imaginary axis.

This also proves a quantitative band. In the [holomorphic endpoint equation](./absolute-shtuka-critical-window-complex-zero-lattice.md), the numerator A−(e^z−1)L(z) is exactly P(e^z). There is δ>0 for which it is bounded below by a positive constant throughout −δ≤Re(z)≤0. The other endpoint factor A+(e^z−1)R(z) is bounded there uniformly in Im(z) (shrink δ below log p so its geometric denominators avoid zero). On that strip the discrete endpoint expansion after multiplication by e^z−1 has exponential error uniformly in Im(z): extending the retained geometric tails costs at most O(poly(k)e^(−c k)), and any discarded rank-deficient part retains its exponential factor. Thus the equation takes the form
```
(e^z−1) F_k(z) = e^(kz)[A+(e^z−1)R(z)] − P(e^z) + O(poly(k)e^(−ck)).
```
For a sufficiently large fixed constant H the first term is too small when −δ≤Re(z)≤−H/k. Hence this **entire vertical band is zero-free** for large k, even at arbitrarily large imaginary phase. No assertion is made about possible critical phases where the *other* endpoint factor vanishes.

**Example.** At odd p take T(x,y)=((1+p)x,(1+p²)y), with rank b=2. The polynomial is (p²−p)t(1+pt), giving the logarithm lattice at Re(γ)=1 and Im(γ)=(2j+1)π/log p in the limit. This lattice is genuinely below the critical line Re(γ)=2; it is not among the near-critical zeros.

## Archive connections

- [Moving reflection polynomial guard](./skolem-moving-reflection-polynomial-cutoff-guard.md) retains a polynomial obstruction even when the original observing chart moves. Here the left-half-plane limit likewise simplifies to a polynomial determined directly by local Smith data.
- [Vertical Mondrian padding](./mondrian-loaded-exact-one-closed-square-by-vertical-padding.md) separates a boundary completion from a local feasible clause. Here the subcritical roots are determined by one boundary, while near-critical completion still requires the other endpoint.
- [Phase-blind gap-20 decoders](./gilbreath-gap20-phase-blind-residue-decoders.md) distinguish losing a physical phase from losing data outright. The subcritical formula is uniform in imaginary phase even though the exact finite period sum is not periodic there.

These are zeros of a finite local period partition function, not an arithmetic L-function.

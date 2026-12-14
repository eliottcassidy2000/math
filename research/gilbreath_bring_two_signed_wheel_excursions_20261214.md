# Both signs of the rational Bring wheel see off-line zeros

The [rational quartic-knot statistic](https://github.com/eliottcassidy2000/abstract-structures/commit/975d2a5cae325bde7c813d14b5e9fe309ed3eadc) already gives the exact growth exponent of the negative excursions. Its Landau argument is not normally reversible: a real off-line zero could give a negative singularity and evade the positive-excursion converse. Here an elementary modular-form inequality removes that obstruction. It proves that the completed L-function of the Bring quotient is strictly positive on the **entire real axis**.

By the [explicit conductor-50 identification](https://github.com/eliottcassidy2000/math/commit/4385212b30b9a864cd44cb051e417a72addc934e), the form is [50.2.a.a](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/50/2/a/a/). Its first five coefficients are 1,−1,1,1,0. Put q=exp(−2πy). For y≥1/√50 we have q<3/7: 2π/√50>7/8, and the first four exponential Taylor terms give exp(7/8)>7/3. The Hecke recurrence and Hasse give |a_n|≤d(n)√n≤2n, including the bad primes by their local factors. Hence, uniformly throughout this half of the imaginary axis,
```
f(iy)/q ≥ 1−q−2Σ_(n≥6) n q^(n−1)
        ≥ 4/7 − 2(3/7)^5 [6/(1−3/7)+(3/7)/(1−3/7)^2]
        = 30905/134456 > 0.
```
The two known positive terms were simply dropped. The Fricke eigenvalue is −1, so on the imaginary axis f(i/(50y))=50y² f(iy). This transports strict positivity to y<1/√50. The Mellin transform
```
Λ(E,s) = 50^(s/2) ∫_0^∞ f(iy)y^(s−1) dy
```
converges absolutely for all real s (cusp decay at infinity, then Fricke at zero). Its integrand is strictly positive and hence there are no real zeros of Λ. The statement concerns the completed function, not the trivial zeros of the uncompleted L-function.

## Two-sided excursion theorem

Let w_p=30W_p−11p as above and H(X)=Σ_(5<p≤X) (w_p/p)(1−p/X). Put H_+(X)=max(H(X),0), H_−(X)=max(−H(X),0). If β_* is the supremum of real parts of the nontrivial zeros, then **both signs separately** satisfy
```
limsup_(n→∞) log(1+H_±(n⁴))/log(n⁴) = β_*−1.
```
For the upper bound use the Mellin contour and deweighting from the cited rational excursion proof, which bound |H(X)| by O_ε(X^(β_*−1+ε)). For the converse, suppose either sign is at most C X^δ at the knots with δ≥0. The cited chord estimate extends the one-sided inequality to all large X with only a change in C. Accordingly one of C X^δ+H(X) and C X^δ−H(X), after discarding a bounded initial interval, is nonnegative. Its Mellin transform has, up to the added pole at u=δ and analytic terms, the function ±log L(E,1+u)/[u(u+1)]. A zero with Re ρ>1+δ forces the nonnegative transform's convergence abscissa to be strictly greater than δ. Landau then requires a real singularity at that abscissa, impossible by the real-axis nonvanishing just proved. Thus neither sign can obey a smaller exponent. At β_*=1 the lower bound zero is automatic. If RH fails, there are quantitatively large excursions in **both directions**. This theorem does not exclude nonreal off-line zeros or establish RH.

The extra ingredient is curve-specific: positivity of the modular form on the imaginary axis, not just analytic rank zero at a single point.

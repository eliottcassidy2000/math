# Linear-scale polynomial divisor sparsity and the sharp clipped budget

Starting from [the square-sum density-one argument](https://github.com/eliottcassidy2000/math/blob/8ae8167166ef4a4171f7dc13e327c6394b207211/research/square_sum_fixed_nonsquare_centers_sharp_coefficient_one_20261214.md), there are two separate statements.

1. For any fixed primitive irreducible F∈Z[x] of degree at least 2 and any fixed 0<α<β, only o(X) integers a∈[1,X] have a positive divisor of F(a) in (αX,βX]. The mean incidence count is nevertheless asymptotically a positive constant. A fixed nonprimitive content can be handled by the finite decomposition d=c n across its prime support or by taking a finite union of rescaled windows for the primitive part.
2. The sharp **finite-prime, first-moment-only** bound, when one marks all good primes ≤z, has order
```
(log z)^(-δ) / sqrt(log log z),
δ = 1 − (1+log log 2)/log 2 = 0.086071332… .
```
The same logarithmic exponent occurs in [Ford–Qian’s linear-scale conjecture](https://arxiv.org/pdf/1910.02832#page=3) for actual divisors. Their conjectured denominator has an additional factor log log X. **Here z is mark depth, not X. The two limits cannot be interchanged with this argument, and no rate for the actual o(X) is asserted.**

## 1. General primitive polynomial and its local incidence means

Write ρ(n) for the number of roots of F modulo n. Exclude the finitely many primes dividing the leading coefficient or discriminant. At a good prime p with h_p=ρ(p), Hensel gives ρ(p^k)=h_p for all k≥1. [Ford–Qian, Lemmas 2.1–2.2](https://arxiv.org/pdf/1910.02832#page=4) give
```
L(z)=Σ_(good p≤z) h_p/p=log log z+O_F(1),
Σ_(n≤Y)ρ(n)∼λ_F Y, λ_F>0.
```
On deleting a fixed set S of good primes from the moduli, the latter constant becomes λ_F/∏_(p∈S) E_p, with E_p=1+h_p/(p−1). This follows by convolving with the inverses of the finitely many local Euler factors. One can remove any finitely many small primes from the marks first, so these reciprocal local series are absolutely convergent at 1.

At fixed q=∏_(p∈S)p^K in a residue r where all valuations v_p(F(r))<K, put T=∏p^v_p. The de-contented polynomial G(w)=F(qw+r)/T is primitive irreducible. At a prime of q, its constant coefficient is a unit and all higher coefficients are divisible by p; off q the affine substitution and division by T are units modulo every prime power, so its root counts are those of F. Consequently [Hooley’s general irreducible primitive theorem](https://doi.org/10.1112/S0025579300003466) applies to G. Each d=c n, where c|T and (n,q)=1, contributes the same conditional incidence mean λ_F log(β/α)/∏E_p: n runs in (αX/c,βX/c] and the root fractions at modulus n see an interval of real length X/(qn). Integrating dn/n accounts for the same logarithmic factor for each c. Thus the full conditional mean is A∏(1+v_p)/E_p, with A=λ_F log(β/α).

For uniform residues the local variables V_p are independent, Pr(V_p≥k)=h_p/p^k for k≥1. Clip the conditional mean at 1 to bound the probability of a hit. First let X→∞ with marks and K fixed, then K→∞ (high-valuation class mass tends to zero). This proves the bound U_S(A)=E min(1,A∏(1+V_p)/E_p) on the upper hit density. The following exact asymptotic order of U implies statement 1 by letting z→∞ only after these limits. The unmarked first-moment statement follows from the same calculation with S empty.

## 2. Multiplication-table exponent from the optimal fractional tilt

Let S be all retained good primes through z, W=log A+∑ log((1+V_p)/E_p), and let 0<t<1. Then
```
log E exp(tW) = [2^t−1−t] L(z) + O_(F,A,t)(1).
```
Indeed V_p=1 has probability h_p/p+O_F(p^−2), and all higher valuations contribute O_F(p^−2) to fixed moments. The unique minimizer is t*=−log(log 2)/log 2=0.52876637…, and 1+t*−2^t*=δ. This explains the Ford–Qian exponent without using any divisor-clustering theorem. The calculation for only split primes of a quadratic matches the same δ because h_p=2 there, while their reciprocal mass is half the full mass.

The bound from a single fractional moment would give exp(−δ L). Clipping recovers a further factor L^(−1/2), and that factor is sharp.

## 3. Why clipping gains exactly one square root

Use the tilted probability Q with density exp(t*W)/E exp(t*W). The primes remain independent. Multiplying back gives
```
U_S(A) = (E exp(t*W)) E_Q K(W),
K(w)=exp(−t*w) for w≥0, exp((1−t*)w) for w<0.
```
Under Q, the events V_p≥2 have probability O_F(p^−2). The probability that none occurs is bounded below by a positive constant, uniformly in z. Conditioned on this event the V_p are independent Bernoulli variables, with probabilities q_p=2^t* h_p/p+O_F(p^−2). Their sum has mean and variance 2^t* L+O_F(1). Moreover the integer nearest (∑log E_p−log A)/log 2 is within O_(F,A)(1) of this mean because 2^t* log 2=1. The Bernoulli local limit estimate at that integer is ≍1/sqrt(L). For completeness, Fourier inversion gives it: after centering, for u=v/sqrt(variance) the product tends to exp(−v²/2) by the cubic remainder bound O(L|u|³), and its absolute value on [−π,π] is at most exp(−c L u²) from the Bernoulli product. Dominated convergence gives the central local estimate. At the selected integer W=O(1), hence K(W) is bounded below, yielding the lower bound.

For the upper bound condition on the entire set B={p:V_p≥2} and its values. The other variables are still independent Bernoulli with the same q_p as above; B only shifts W and removes coordinates. The expected removed Bernoulli variance is O_F(∑p^−3)=O_F(1). By Markov the event that at least half of the variance is removed has probability O_F(1/L). On its complement the Fourier absolute-value bound gives maximal atom O_F(1/sqrt(L)). The remaining W takes values on a shifted lattice of spacing log 2. The sum of K over any such shifted lattice is uniformly bounded since K decays exponentially in both directions. This proves E_Q K(W)≍1/sqrt(L) and completes the claimed order.

## Scope and transfer

In a fixed marked class, a nonnegative integer incidence count of mean μ can have hit probability as large as min(1,μ): take a Bernoulli variable if μ≤1 and mix the adjacent positive integers otherwise. Thus the clipped budget is sharp given only the conditional first moments and the marked class masses. To remove another log log factor, one must retain some information about which divisors cluster or co-occur, not merely make a better choice of fractional exponent. To turn a z-rate into an X-rate requires uniform control of the conditional incidence theorem in a growing modulus, absent here.

Archive transfers: [source-weighted Collatz reset tails](https://github.com/eliottcassidy2000/math/blob/11f85d93cc29c48409d218be0c292b3d9c57a4ff/05-knowledge/results/pinned_discrepancy_reset_tails_20261029/README.md) preserve the source weights before applying a nonlinear bound; [Chan–Pak collision-wave ledgers](https://github.com/eliottcassidy2000/math/blob/3abb4070bebe28b08d9b894d6fd93c3f2879278e/05-knowledge/results/chanpak_waves_20261113/README.md) separate presentation mass from occupied output classes; [mixed-radix Frobenius thresholds](https://github.com/eliottcassidy2000/math/blob/9d7c477bdf5478c6ca4cc2ba47e353103906753d/05-knowledge/results/hilbert12_mixed_radix_carry_joint_frobenius_20261210.md) keep exact local coordinates before aggregating a cutoff. Here all three suggest clipping conditional incidence means before averaging, then asking which lost statistic could beat the sharp envelope.

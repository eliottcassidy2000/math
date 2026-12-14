# Four endpoint probes recover both unknown mass and mean

This removes the remaining mass anchor in the [half-grid identifiability theorem](https://github.com/eliottcassidy2000/math/blob/5fbd8569f2a394a3f12122b6aeeee82b11345c60/research/gilbreath_squared_fold_tomography_without_anchor_20261214.md). The [parallel four-read decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/64f80516d5dcf3a1a6416a962b97582e286ce7ae/abstract-concepts/gilbreath-squared-energy-tomography-without-mean-anchor.md) recovers the mean when the total mass is known; here **neither is given**. Four endpoint probes still suffice for every batch with at least three distinct integer heights. Treat the read as the unnormalized total over named pairs, not the average over them; with only normalized energy no procedure could recover total multiplicity.

Let \(P(t)\) denote one-fourth the loss of the sum of squared pair distances after folding a fresh copy about \(t\). Put the smallest and largest occupied heights at 0 and \(T\) by translation. Let \(a,b\) be their masses, \(N\) the total mass, and \(\mu\) the mean. Write
\[
 P(t)=\left(\sum_i w_i(t-h_i)_+\right)
      \left(\sum_i w_i(h_i-t)_+\right).
\]
In the first and last unit cells its exact forms are
\[
 P(t)=K_L\,t(u-t),\qquad P(t)=K_R\,(t-v)(T-t).
\]
The two unknown parameters on each side follow from two nonzero reads, for example at \(1/2,1\) and \(T-1,T-1/2\) (one read may be shared when \(T=2\)). No support point lies strictly inside these unit cells. Here \(u\) is the mean excluding the mass at 0, and \(v\) the mean excluding the mass at \(T\). With an interior occupied height,
\[
 0<v<\mu<u<T,\qquad
 a/N=1-\mu/u,\qquad b/N=(\mu-v)/(T-v).
\]
As \(K_L=a(N-a)\) and \(K_R=b(N-b)\), their ratio gives
\[
 \frac{K_Lu^2}{K_R(T-v)^2}
       =\frac{(u-\mu)\mu}{(\mu-v)(T-\mu)} .
\]
The right side is strictly decreasing from infinity to zero on \(v<\mu<u\). Its logarithmic derivative is
\[
 \left({1\over\mu}-{1\over\mu-v}\right)
 +\left({1\over T-\mu}-{1\over u-\mu}\right)<0.
\]
Thus select the unique root of a quadratic in \(v<\mu<u\). Recover
\(N=\sqrt{K_L/[(1-\mu/u)(\mu/u)]}\) and the signed first moment \(N\mu\). No neighboring interior knot, normalization, or prior histogram is needed. On an integer batch the quadratic has a rational mean root and the positive square root gives the integral mass. With just two occupied heights, \(v=0,u=T\) and the ratio is constant. The observed curve then only gives the endpoint mass product \(ab\), not their sum; e.g. masses \((1,6)\) and \((2,3)\) agree on every driver.

## Sparse use and the search boundary

If an interior driver with positive loss is known, the two endpoints can first be located with two binary searches: positivity is exactly the open interval between them. From the recovered \(N,N\mu\), the already-known difference of the two hinge sums is \(Nt-N\mu\); their product is \(P(t)\). The square root of \((Nt-N\mu)^2+4P(t)\) is their sum, the convex function \(\sum_i w_i|t-h_i|\). The [sparse convex subdivision](https://github.com/eliottcassidy2000/math/blob/2aaf5998d70ebbdb2e62dcd172d50d1a34373a03/research/gilbreath_fold_squared_pair_energy_exact_sparse_tomography_20261214.md) now recovers \(k\) occupied heights in an integer window of width \(D\) with \(O(k(1+\log((D+1)/k)))\) loss reads, including the initial logarithmic endpoint search. Each active midpoint recursion sees at least one slope jump, so there are \(O(\min(2^j,k))\) active intervals on level \(j\); affine intervals are discarded because equality at their midpoint against the endpoint chord is exact. Probe fractions can be implemented by rescaling a programmable integer fold, not by choosing a real prime append.

Without even an interior positive-loss witness or a support bracket, a deterministic algorithm can need order \(D\) driver queries: place three unit masses at three successive integers, then translate that block into one of linearly many disjoint open subintervals of width two. Every query outside its open subinterval yields zero. The same obstruction gives a linear worst-case query lower bound for bounded-error randomized algorithms, by choosing the block uniformly: any deterministic \(q\)-query algorithm can locate at most \(q\) blocks on its all-zero path, and can guess at most one remaining block. This separates finding the support from reading its marks once reached.

The [older scalar-versus-Toeplitz separation](https://github.com/eliottcassidy2000/math/blob/1dd0a66d0941699a64da615d1c560a79a2779d14/01-canon/theorems/THM-2117-scalar-fourier-insufficiency-and-full-toeplitz-separation.md) supplies the caution: one unmarked scalar loses correlations. Here two boundary quadratics share a single unknown mean, and monotonicity is precisely what glues them. These are probes on the *same batch*, not different prime windows with a changing driver, nor a Gilbreath proof.

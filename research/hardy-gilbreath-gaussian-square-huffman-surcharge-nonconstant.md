# The resonant Gaussian-square Huffman surcharge really oscillates

This closes the qualitative question left by the [growing-binomial-modulus phase law](https://github.com/eliottcassidy2000/math/blob/7a34eed17c0216fea89a886653446a40d479ba3d/research/hardy-gilbreath-growing-count-congruence-phase-lock.md), using the [exact arbitrary-phase Kraft dual](https://github.com/eliottcassidy2000/math/blob/204d743df89df5148bcf7a4cf7a002cb0a02db2b/research/lagrange-gilbreath-arbitrary-phase-law-exact-huffman-dual.md). For the convergent moduli with m=h³, the possible limiting binary prefix surcharges form a **nondegenerate interval**, not one universal constant. This conclusion is analytic and does not depend on a numerical optimizer.

Let W=Z²/(2 ln 2) for standard normal Z. Define g(v)=2^v−v on [0,1], periodically, and G(x)=E[g({x+W})]. The surcharge at phase shift θ is
```
R(θ) = max_(0≤s≤1) [s − 2^s + G(θ+s)].
```
The wrapped W has a positive integrable density on the whole circle; hence G is continuously differentiable since the periodic g is Lipschitz with bounded almost-everywhere derivative and translation of the density is continuous in L¹. For every θ the optimizing s is unique and lies in (0,1): its Kraft sum E[2^(Θ−floor(Θ+s))] is continuous and strictly decreases from above one to below one, where Θ={θ+W}. Strict decrease follows because every rounding interval of positive length has positive density. Differentiating the objective in s yields exactly 1−(ln 2)2^s times the Kraft deficiency in the equivalent form (Kraft minus one)·(ln 2)2^s; directly the derivative is (ln 2)2^s(Kraft−1).

The envelope derivative is R′(θ)=G′(θ+s(θ)). If R were constant, G′ would vanish at every optimizing phase. The first-order equation 1−(ln 2)2^s+G′=0 would then force s(θ)=log₂(1/ln 2) for all θ. Hence G′ would vanish everywhere. But for a nonzero integer k the coefficient of g is
```
ln 2 / [(2πik)(ln 2−2πik)] ,
```
and the wrapped Gaussian-square characteristic coefficient is (1−2πik/ln 2)^(−1/2), up to conjugation depending on Fourier convention. Neither vanishes. Thus G and R are nonconstant. The same argument works for any positive-density circular phase with a nonzero Fourier mode, not just this Gaussian limit.

**All shifts are attainable.** For a given h and m=h³, varying the conditioned congruence class makes its closest representative b to mp range over h consecutive integers (choose any fixed tie convention). The h consecutive irrational phases βb become dense uniformly over the initial phase, by density of the irrational rotation and translation. Hence the limiting shift can be any θ, choosing the residue class separately at each convergent. The finite-characteristic maximum label mass tends to zero; the Kraft-dual continuity result transfers each phase to its actual Huffman surcharge limit. Since R is continuous and nonconstant, its range is a nondegenerate closed interval.

**Independent numerical check (not needed by the proof).** Put t=θ+s. On j−t≤W<j+1−t the factor 2^W in 2^{frac(t+W)} cancels the exponential in the density of W. Thus this expectation is
```
2 sqrt(ln 2/π) Σ_(j≥floor t) 2^(t−j)
 [sqrt(max(0,j+1−t))−sqrt(max(0,j−t))].
```
Solve that expectation =2^s and evaluate s−E[{t+W}]. The latter expectation uses E W=1/(2 ln 2) and the normal tail for each threshold W≥j−t. Direct band summation gives approximately 0.022945 bits at θ=0 and 0.041644 bits at θ=1/2, independently of Neményi's Fourier-grid calculation. These sample values are not claims about extrema.

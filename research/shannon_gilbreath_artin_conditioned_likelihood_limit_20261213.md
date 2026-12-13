# Conditional likelihood limit for the Artin-screened two-tail reset shapes

Assume Hooley's splitting-field GRH for 2, as in [the cutoff shape asymptotic](https://github.com/eliottcassidy2000/math/commit/9fb1502555c27efd406ecd8df310460d96282828). On a uniformly chosen admissible two-tail shape at cap 2^k, the product of the **non-Artin** singular-series ratios converges in law to the independent local product below. This does not establish convergence of the means of the finite-k products, or any assertion about actual prime occurrence.

Let A be the odd Artin primes for 2. For each odd p outside A put a=ord_p(2), b=p−a. Draw J_p independently across p with probabilities
```
P(J_p=0)=a²/p²,
P(J_p=1)=(2ab+b)/p²,
P(J_p=2)=b(b−1)/p².
```
The limiting factor is R_p=(1−J_p/b)/(1−1/p)^2. For instance p=7 has probabilities 9/49,28/49,12/49. The limiting product itself converges almost surely and in L2 and has mean 1. These statements about the limiting random product are not claims of uniform integrability of the finite shape weights.

## 1. Conditional fixed-wheel residues

Write S(x) for the number of odd integers <=x with no A-prime factor, and f for its completely multiplicative indicator. The shape asymptotic gives S(x)~C x/(log x)^δ, where δ is Artin's constant. For every fixed squarefree odd M supported on primes outside A, the f-count in **every** residue mod M is asymptotic to S(x)/M.

For a nonprincipal Dirichlet character chi modulo any divisor of M, apply the usual [Halász mean-value bound](https://arxiv.org/abs/1706.03749) to f chi. Its pretentious distance squared from n^(it), uniformly for |t|<=log x, is at least
```
δ log log x + (1/4) log log x - O(log log log x).
```
The first term comes from f(p)=0 at p in A, by Hooley. Separately, p≡1 mod 8 are all outside A. On that progression, chi is nonprincipal as p ranges modulo the odd conductor (CRT). The sum of chi(p)p^(-it)/p there is O(log log log x) uniformly in that t-range: truncate first at y=exp(C_M (log log x)^2), bound that prefix trivially, and apply partial summation to the fixed-modulus prime-number theorem with error O_M(v exp(-c_M sqrt(log v))) beyond y. The main terms cancel by character orthogonality and large enough C_M absorbs the derivative factor 1+|t|. All other primes give nonnegative terms in the distance. Halász gives o(S(x)), because both the exponential-distance term and x/sqrt(log x) are o(x/(log x)^δ) and δ<1/2.

Character orthogonality now gives equal shares among reduced classes; the total on units is S(x) prod_(p|M)(1−1/p)(1+o(1)) by inclusion-exclusion and complete multiplicativity at these primes. Thus each reduced class has S(x)/M. For a nonreduced class c put d=gcd(c,M); write n=d m and count the reduced class c/d mod M/d up to x/d, using f(dm)=f(m). Scaling S gives the same S(x)/M. For M/d=1 this is immediate.

Next write B_k(x) for the count of odd integers <=x with no A divisor ≤k. Uniformly for x comparable to k², the same cutoff decomposition as for the shape theorem gives B_k(x)/M in every residue mod M, asymptotically. For the zero-escaped-factor term use the preceding result. For one escaped factor p>k, p is a unit mod M for large k, so the cofactor simply has a reindexed fixed residue. For p≤x^(1−η) the preceding asymptotic applies uniformly once x/p≥x^η; for p>x^(1−η) use the same unrestricted cofactor upper bound as in the shape theorem before taking η to zero. Two or more escaped factors are part of the lower-order error there.

Finally the shape coordinates a=2u−1, b=4u−1+2v range over the actual growing parabolic bank. For the linear coordinate the admissibility condition can differ from f(a)=1 only on O(k/log k) large Artin primes, plus an endpoint; changing all their slices costs O(k³/log k), negligible since 2δ<1. For each macroscopic u, the terminal b-count in a fixed residue uses B_k(x)/M and is uniform in u away from u=o(k). Weighted summation in u, using the first residue theorem, gives a factor 1/M for a also. The small-u contributions and the p=k+1 wheel are negligible as in the shape proof, independently of any chosen residues. It follows that (a,b) is asymptotically uniform mod M on the admissible bank. The actual offsets U,V are 4a and 2b, invertible rescalings at odd M.

## 2. Product law

For fixed p the old prefix has saturated its orbit of size a as k tends to infinity. With U,V independent uniform mod p, J is the number of distinct new residues not in that prefix. The three counts above follow by designating old versus new residues and separating two equal new residues from two distinct ones. CRT supplies independence across any finite bank. Each ratio averages exactly 1. Its deviation from 1 is O(1/p) uniformly on odd non-Artin p, since a≤(p−1)/2. Standard convergence of independent centered log increments with summable variances and absolutely summable log means gives a finite log almost surely; or use the independent-product L2 martingale bound to get L2 convergence and mean 1. These agree.

The [conditional fixed-cutoff tail theorem](https://github.com/eliottcassidy2000/math/commit/1c80f0670125a98325eb43f384e8ce05723dcc6a) bounds the limiting mean absolute log error beyond W by O(W^(-1/2)). This upgrades the finite-wheel joint law to the full non-Artin likelihood limit. The deterministic normalization over Artin primes is not included in this product.

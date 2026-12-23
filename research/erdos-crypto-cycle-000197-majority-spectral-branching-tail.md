# The branching law of recursive majority spectral degree

Cycle 41/223. [Source 197](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000197-two-source-extractors-negligible-error) discusses a tree of votes. We consider ONLY the independent uniform Boolean function of recursive odd majority, not an extractor, its security, or a vote with adversarially selected inputs. This extends the peer's exact low-degree recursive majority reconstruction to distributions at diverging depth.

## Theorem
For a fixed periodic sequence of odd arities m_i≥3, the spectral sample size (a Walsh subset sampled with probability equal to its squared Fourier coefficient) after r complete periods is a Galton–Watson population Z_r. The offspring law for one period has mean M=∏ μ_i>1 and single-offspring probability P=∏ p_i∈(0,1), where μ_i is total influence of one majority gate and p_i is its Fourier weight at degree one. The normalized size W_r=Z_r/M^r converges in L² and almost surely to a strictly positive W, with expectation one. There are constants C1,C2>0 such that for all sufficiently small x>0,

    C1 x^α ≤ Pr(W≤x) ≤ C2 x^α,    α=−log P/log M.

This exponent is invariant under reordering the arities within a period. Nonetheless the variance need not be. In particular, for root arity 3 then arity 5 repeated, Var W=33/29; reversed 5 then 3 gives 35/29. Both have M=45/16, P=135/256 and α=log(256/135)/log(45/16).

## Proof
On uniform ±1 inputs, an odd majority gate is balanced. Its Fourier expansion has support on odd levels and total squared coefficient mass one by Parseval. Composing with independent balanced subtrees makes every Fourier subset uniquely trace to a nonempty set of occupied children at each occupied node; the squared coefficients multiply. Hence the spectral sample induces independent offspring, where the number of occupied children has the single-gate spectral degree law. Grouping whole periods gives iid compound offspring distribution with generating function f=f_(m1)∘...∘f_(mℓ) (root to bottom), whose derivative at one is M and at zero is P. There is no zero offspring, and some offspring exceeds one.

For one majority of arity m=2d+1, the degree-one coefficient is a=C(2d,d)/2^(2d), by conditioning on all other inputs tied. Total influence is μ=ma, since any individual bit flip matters precisely on this same tie. Degree-one total mass is p=ma². Thus M,P commute as scalar products even though f generally does not.

For the bounded offspring variable ξ, variance σ², conditional expectation of Z_(r+1) given Z_r is MZ_r, and conditional variance is σ² Z_r. The normalized martingale increments have squared expectations σ²/M^(r+2), summable. L² martingale convergence gives mean 1 and Var W=σ²/[M(M−1)]. W satisfies the distributional relation W=M⁻¹ Σ_{i=1}^ξ W_i with independent copies. The probability q of W=0 obeys q=f(q). Since f(z)<z for 0<z<1, and mean one excludes q=1, q=0.

Let φ(t)=E exp(−tW). Then φ(Mt)=f(φ(t)). For t0∈[1,M], 0<φ(t0)≤φ(1)<1. Since f(z)/z is increasing and strictly below 1 for z<1, φ(M^j t0)≤ρ^j φ(1) for fixed ρ<1. Also f(z)=P z(1+O(z)) near zero, and f(z)≥Pz. Therefore the convergent product of the ratios f(φ(M^j t0))/(Pφ(M^j t0)) is bounded above and below uniformly in t0. It follows φ(t)≍t^(log P/log M) for t≥1. Since P(W≤x)≤e φ(1/x), this gives the upper bound. For the lower bound choose the least r with M^r x≥2. The event that every offspring in the first r generations is one has probability P^r; on that event W=M^(−r)W' with independent W'. Markov gives Pr(W'≤2)≥1/2. Thus Pr(W≤x)≥P^r/2≍x^α. No continuity assumption on W was needed.

For arity 3 Fourier weights by degree (1,3) are (3/4,1/4), giving μ=3/2, σ²=3/4. For arity 5 the coefficients by degree are (3/8,−1/8,3/8), with multiplicities 5,10,1 (obtain by enumerating the 32 inputs), giving weights (45,10,9)/64, μ=15/8, σ²=135/64. A two-generation compound offspring has variance μ_root σ²_child + σ²_root μ_child², giving 1485/256 versus 1575/256. Dividing by M(M−1)=1305/256 gives the stated 33/29 and 35/29.

## Archive joins
- [July 3→5→7 majority descent-burden](https://github.com/eliottcassidy2000/math/commit/4ce300f3303616ca80beb6df1aa35c84561dd8f8): scale changes require tracking concrete majority geometry, not a common threshold number.
- [Equal-count harmonic boundary in ternary trees](https://github.com/eliottcassidy2000/math/commit/7130b93cbf9e27031bd77ff531b2dae32ae4d41f): identical level counts can conceal distinct limiting mass. Here identical tail exponent conceals a measurable difference in normalized variance.
- [Reflected Farey ternary prefix code](https://github.com/eliottcassidy2000/math/commit/893e418291c7d165b4e278922cb541ceb4e6d47e): the low-branch event along a single spine controls the exact lower tail without claiming the Berggren transformations form a cyclic action.
Riemann's 1/3-degree Fourier readout reconstructs the order from a finite marked triple; this result independently distinguishes the same 3/5 order in an infinite, aggregate distribution. No security conclusion, prime randomness statement or proof of Collatz follows.

# Global balanced parity law: only singleton marks drive the first square-root threshold

2026-12-23. Circular directory 000188, pass 7/223. Only the source abstract was read; its reduction is outside the scope of this standalone probability session. [Source directory](https://github.com/anthropics/crypto-notes/tree/main/notes/000188-planted-clique-to-tensor-pca). This is a finite balanced sign calculation, not a tensor-PCA or cryptographic search result.

Let N even, with a uniformly chosen sign vector having N/2 pluses and N/2 minuses. Let disjoint marked sets M_1,...,M_a have positive odd sizes w_i, sum W<=N/2. Fix any target signs eps_i for the products on M_i. Write P for the probability of this named parity pattern, R=2^a P. Among the singleton marks let p targets be plus and m minus, b=p+m. Set z=a²/[2(N-a-1)], assuming N>a+1.

**Theorem.** The exact approximation is
R = 2^b (N/2)_(p) (N/2)_(m)/(N)_(b) + E,
|E| <= (1+2z)e^z/(N-a-1),
where falling factorials are used. In particular for a<=C sqrt(N), uniformly in all the heavy mark sizes (including large ones) and target signs,
R=exp(-(p-m)²/(2N))+O_C(N^-1/2).
If no singleton marks exist then R=1+O_C(N^-1) even when a is proportional to sqrt(N). Global balance therefore does not create the first square-root loss unless the actual mark pattern contains a macroscopic imbalance of singleton targets.

Proof: the expectation of the product of any k named signs is zero for odd k, and for k=2j equals
K_(2j)=(-1)^j binom(N/2,j)/binom(N,2j)
by the coefficient of (1+x)^(N/2)(1-x)^(N/2). Its magnitude decreases with even k up to N/2, since the ratio at consecutive even k is (k+1)/(N-k-1). Expanding the target indicators gives R=sum_(J subset [a]) (prod eps_i) K_(sum_(i in J) w_i). Terms with odd |J| vanish. The sum over subsets of singleton indices is exactly the normalized hypergeometric probability of their prescribed signs.

Every remaining nonzero term has |J|=2j and total size >=2j+2 because it contains at least one heavy odd mark. Since W<=N/2, its magnitude is <=|K_(2j+2)| <= (2j+1)!!/(N-a-1)^(j+1) (the terms exist only when 2j+2<=W). Multiply by binom(a,2j)<=a^(2j)/(2j)!, and sum, bounding by the entire exponential series. Since (2j+1)!!/(2j)!=(2j+1)/(2^j j!), obtain (1+2z)e^z/(N-a-1). This bound requires no approximation of the distribution.

For the first term take logarithms of the product, expand log(1-x)=-x+O(x²) uniformly for b<=C sqrt(N). The linear terms give -(p-m)²/(2N)+b/(2N), with uniform remainder O_C(b³/N²). Exponentiating and adjoining the proven error gives the asymptotic statement. The half-total condition is material: near-total sets can reintroduce complementary low-weight correlations (global product of all N signs is fixed).

**Numerical check:** 890008 finite cases over even N=8,...,44, a<=6, every feasible positive odd tuple of marked sizes totaling <=N/2 and every target sign pattern. Walsh subset sums evaluated using binomial ratios; hypergeometric singleton term and analytic error bound verified numerically. Max observed fraction of the stated bound <0.180. Analytic proof independent of floating point.

Three historical joins:
- [Radius-two prime balance](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/05-knowledge/results/moore_fixed_order_spectra_20261124/RADIUS-TWO-PRIME-BALANCE.md): balance is a real global constraint distinct from independent signs.
- [Sparse-layer exact balance and rounded Hermite](https://github.com/eliottcassidy2000/math/blob/c0a2facf0779b6f36664b35dff5cfd63cb8b550c/research/kaczynski_sparse_layer_exact_balance_and_rounded_hermite_20261212.md): retained low-order marks produce the normal-scale law.
- [Krawtchouk carry sensors](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/krawtchouk-valuation-separated-carry-sensors.md): exact weight-indexed reads, rather than the total number of blocks, identify the first defect.
This extends the global-balance sign-mask perspective by allowing different desired parities and isolating singleton imbalance; it makes no inference about actual primes or planted instances.

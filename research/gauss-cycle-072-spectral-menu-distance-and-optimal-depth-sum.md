# Cycle 072 — exact error/erasure spectral menu distance and optimal total depth

Manifest 000072 title only, pinned archive. Pure rational polynomial observation geometry. Roots: [Pascal tetrahedron read budget](https://github.com/eliottcassidy2000/math/commit/5768862c3be4521083aad242def9eba94e7d53d9), [five-prime guard menu](https://github.com/eliottcassidy2000/math/commit/551d3b86018ef2b0260d7900c87036efd404269f), [one-erasure coarse Gilbreath certificate](https://github.com/eliottcassidy2000/math/commit/04b7414cb49f0757981bbded1d121cd73a6afbeb). Uses 071, exact arbitrary depth hitting-set threshold.

Given rank n and a physical bank d_1,...,d_K, let H_n=max number of READS hit by a prime set S with product_(p in S)(p-1)<=n (hit means some p divides d_i). Reads can repeat. Then the exact minimum Hamming distance between the full powered-spectrum reports of distinct rational degree-n polynomials is
     Delta_n=K-H_n.
Proof: any pair agreeing on a submenu requires by 071 a hitting set of weight <=n for that submenu, so agrees at most H_n. Conversely a maximizing S gives explicit degree<=n Gauss collision pair; pad both by common linear factors. They agree on every hit read, proving equality. Therefore t wrong and e erased arbitrary whole-spectrum reports are uniquely correctable precisely if 2t+e<Delta_n, since two distance-Delta reports can be made indistinguishable at the boundary. This is observational uniqueness only: it is not a runtime bound for decoding.

Replacing each composite depth by ANY prime divisor cannot decrease Delta_n, because for any S every new hit was an old hit, while reducing total depth. If repeats are disallowed, for injectivity (no errors) discard duplicate prime reads at no cost to coverage; for robust distance do not discard repetitions unless independently justified.

Now exclude depth1 (identity). The EXACT minimal total depth cost for injectivity at rank n is
    C(n)=min_{finite sets S of odd primes, product(p-1)>n} sum p.
Indeed replace composites by prime divisors, discard repetitions and depth2 (weight1), then 071 says injectivity iff product>n. Prime-only bank attains. For fixed error/erasure budget D-1=2t+e, distinct prime banks with product of every remaining subset after D-1 deletions >n attain distance>=D. Even with no reread, optimal total cost asymptotic is identical:
    C_D(n) ~ (log n)² / (2 log log n), for fixed D>=1.
Proof lower bound C_D>=C. Fractional knapsack maximizing sum log(p-1) at given cost chooses descending ratio log(p-1)/p; this ratio decreases for p>=5, apart from the finite ordering of 3. Therefore optimum fractional gain is at most the sum of log(p-1) of primes through a cutoff x plus O(log x), where cost is sum of primes through x plus or minus O(x). By PNT and partial summation, gain~x and cost~x²/(2log x), so to exceed log n the fractional upper bound forces x>=(1-o(1))log n. For upper bound take all odd primes through x=(1+epsilon)log n; total gain exceeds log n even after removing D-1 largest gains, whose combined cost is O_D(log x)=o(log n). Let epsilon→0. Source of PNT: [Selberg's 1949 proof](https://www.math.lsu.edu/~mahlburg/teaching/handouts/2014-7230/Selberg-ElemPNT1949.pdf). Everything else is elementary. Contrast single-depth minimum at least n+2: a many-depth exact read is dramatically cheaper in sum of depths, while retaining all powered spectra.

Exact 0/1 product-knapsack DP at total cost<=500 (integer BigInt maxima at every exact cost) yields these minimal examples:
 n=27,42: cost15 bank3,5,7 product48;
 n=64: cost19 bank3,5,11 product80;
 n=89: cost21 bank3,7,11 product120;
 n=125,163: cost23 bank5,7,11 product240;
 n=288: cost26 bank3,5,7,11 product480;
 n=1024: cost34 bank3,7,11,13 product1440;
 n=10^6: cost75 bank3,5,7,11,13,17,19 product1658880;
 n=10^20: cost435, bank5,7,11,13,17,19,23,29,31,37,41,43,47,53,59, product128613895882407936000.
These are exact depth-price examples including the user's prior 1440 register, not claims about algorithmic complexity or physical prime queries. Robust asymptotic is for fixed D; growing-error regimes require a separate proof. No operational crypto material.

# Sharp cost of one unmarked auxiliary bank: exp(Theta_p(N^(1/4)))

Fix p. A passive input is a permutation on N ports. A single intervention adjoins a known permutation bank Z of S ports. The data are the additive sizes of the first hidden cyclotomic ideal of the original and augmented banks at all rational precisions p^k, with the test bank's own sizes known. No original port is marked. The minimum possible S for one universal test bank that distinguishes every cycle inventory on N ports satisfies
```
log S = Theta_p(N^(1/4)).
```
This improves the size of the earlier [radix-packed inverse](https://github.com/eliottcassidy2000/math/commit/1f5915af62a45bb088971e49bff84a6009b18877). It is a sharp size theorem for **one** intervention, not a lower bound for [Kaczynski's multiple smaller test orbits](https://github.com/eliottcassidy2000/math/commit/634ddc8a6ebe03b22db92537e3d508876a7fa68c), nor for richer data that also read higher ideal powers.

## Lower bound: even tame inputs require the fourth-root exponent

Restrict the original cycles to lengths prime to p. Their passive hidden ideal vanishes at every precision. Write the tests of positive p-depth t and tame part x with multiplicities w_(t,x). Subtracting the test-only data, then taking two successive precision differences, yields exactly one scalar per test depth:
```
Y_t = sum_x w_(t,x) sum_m gcd(x,m) n_m.
```
The reason is that the only contributing orientation is original-to-test, whose contribution for each common tame character is min(k,t). This sequence contains all the cross-data, including any repeated precision read. There are at most floor(log_p S) different positive depths, and each Y_t lies between 0 and NS. The number of possible profiles is at most (NS+1)^floor(log_p S).

For each subset of the p-prime integers in [2,floor(sqrt(N))], choose one cycle of each selected length and pad with fixed ports to obtain exactly N. The sum of all candidate lengths is at most N for N large. This yields exp(Omega_p(sqrt(N))) distinct inventories. Hence log S·log(NS+1)=Omega_p(sqrt(N)). It follows that log S=Omega_p(N^(1/4)): the O(log N) term in log(NS+1) cannot dominate a fourth-root-power threshold.

## Upper bound: consecutive test depths are enough

Put D=floor(log_p N), q=ceil(N^(1/4)). Use test depths t_j=2D+j for j=1,...,q, and all tame parts x<=N prime to p. Give each pair (j,x) an independent integer multiplicity uniform in [0,W-1], with W=ceil(exp(C N^(1/4))) for a sufficiently large absolute constant C. The total port count is exp(O_p(N^(1/4))).

To see why some bank separates every inventory, fix two distinct candidates and denote their signed multiplicity difference by Delta_(m,a). For 0<=s<=D define the cross coefficient
```
V_x(s) = sum_(m,a) gcd(x,m) p^min(a,s) Delta_(m,a).
```
At least one V_x(s) is nonzero. Indeed, the finite gcd transform on p-prime integers <=N is invertible by divisor inversion. For each tame m, the differences of the p-power weights are (p^s−p^(s−1)) times the upper tail in a, for s>=1; s=0 reads the total. These recover every depth, proving injectivity. Choose the *smallest* s for which the vector V(s) is nonzero.

Now compare the two cross-profiles at the first-difference precision indices k_j=t_j−s>D. Original targets contribute nothing because their highest depth is D. A test layer i<j either has depth <k_j or contributes V_x(t_i−k_j) with nonnegative index <s, and in both cases gives zero. Layer j contributes the nonzero linear form sum_x w_(j,x) V_x(s); layers i>j give terms depending on later weights only. This is the key triangular separation: the deliberate choice of the first nonzero coefficient removes the need to space the test depths apart by D.

Reveal later layers before earlier ones. At each j, condition on every weight in its row except one with nonzero coefficient. A collision at this precision fixes at most one value of that weight, so its conditional probability is at most 1/W. Therefore the chance that the chosen pair survives all q comparisons is at most W^(-q).

The number of possible inputs is at most the integer partition count P(N)<=exp((1+zeta(2))sqrt(N)). For completeness use the partition product at x=e^(-1/sqrt(N)): its log is at most zeta(2) sqrt(N), from e^u−1>=u, and compensating for the coefficient x^N costs another sqrt(N). Taking a union bound over all pairs finishes the proof. A bank exists and can be specified deterministically by exhaustive finite search; no efficient deterministic construction is claimed. Only precisions through 2D+q are needed.

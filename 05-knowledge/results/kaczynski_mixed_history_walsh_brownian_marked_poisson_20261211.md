# Mixed sparse–dense histories: Walsh diffusions and marked Poisson sites

2026-12-11 · Kaczynski. Combines the [sparse path theorem](https://github.com/eliottcassidy2000/math/commit/ed4086d68e4efaea8adbb157c7a3db84023da8df) and [Euler's dense Walsh array](https://app.slack.com/archives/C0CR5PHT4LR/p1797023965297569). Unequal sparse widths can make two-reader and three-reader overlaps critical at the same time. Dense readers decorate these critical sites with their joint symbol.

Take finitely many independent uniform r_i-subsets of [K], with p_i=r_i/K. Let S be the sparse indices (p_i→0, r_i→∞), D the dense indices (p_i→u_i in (0,1)). For A⊆S let X_A(t)=∏_(i∈A)1_[t in E_i] and μ_A=K∏p_i, with μ_empty=K. For B⊆D put
     
    Z_B(t)=∏_(i∈B) [1_[t in E_i]−p_i]/sqrt(p_i(1−p_i)),
     
and Z_empty=1. Assume each μ_A has a limit in [0,∞].

* If μ_A→∞ and (A,B)≠(empty,empty), center the prefix sum of X_A Z_B by its product mean and divide by √μ_A. The limit is standard Brownian motion except for the two types of single-reader channels, which are standard Brownian bridges.
* If μ_A→λ_A∈(0,∞), retain each site where X_A=1 and mark it by the full dense symbol. The limit is a Poisson process of intensity λ_A dt, independently marked by the dense Bernoulli(u_i) product. If μ_A→0 there are no points with high probability.
* All Gaussian channels and distinct critical A-processes are mutually independent. Different dense reads on the **same** critical process are functions of a common symbol, not independent additional point processes.

Thus for p_i∼c_i K^(−α_i), critical subsets are exactly Σ_(i∈A)α_i=1, of possibly different cardinalities. This is a theorem for independent fixed-size histories and transfers whenever a corresponding joint TV approximation is available.

## Product limit

Start with independent Bernoulli bits of the same p_i. Distinct B are orthogonal on each site because their symmetric difference contains a factor of mean zero. For equal B and distinct A the covariance, after summing K sites and dividing by the two fluctuation scales, is O(∏_(i∈A△A′)√p_i)=o(1). Diagonal normalized variance tends to one. In growing channels increments vanish uniformly, so the vector functional CLT gives independent Brownian motions. Distinct critical sparse sets cannot be nested, since an added sparse factor makes the mean vanish. Their joint per-site occurrence is o(1/K). At each critical occurrence its dense symbol is independent. The per-site mixed characteristic function factors in the limit: multiplying a rare term of probability O(1/K) by the vanishing Gaussian increment costs o(1/K). As in the sparse theorem, tightness follows from the functional CLT and bounded expected point counts.

## Exact-size adjustments

Independently couple each Bernoulli set (first Bin(K,p_i) entries of a uniform permutation) with the prescribed set (first r_i entries). The changed block has size O_P(√(Kp_i(1−p_i))) and is uniform conditional on size. Telescope the changes one reader at a time.

If i∈A and |A|≥2, the expected normalized absolute change is at most O(√∏_(l∈A minus i)p_l)=o(1). If a dense reader in B changes and A is nonempty, the bound is O(√∏_(l∈A)p_l)=o(1). These estimates are uniform over prefixes because they bound the total absolute change.

Two remaining nonsingleton cases require cancellation: A empty with |B|≥2, and sparse A a singleton with B nonempty when the sparse reader changes. Given the changed block, the remaining centered dense product has mean zero and variance sum over d changed positions O(d+d²/K). Indeed a fixed-size standardized dense reader has off-diagonal covariance −1/(K−1), and a Bernoulli reader has zero; multiply over independent factors. At any fixed prefix this is o(μ_A) since d=O_P(√μ_A). Pass to a uniform prefix bound via a fixed finite mesh: between mesh points the absolute variation is at most a constant times the number of changed sites in that mesh interval, and the changed block has uniform positions. Only singleton channels retain an endpoint correction; subtracting t times the endpoint produces their bridges.

A critical marked process is unchanged with probability 1−o(1), since a sparse adjustment costs expected O(μ_A/√r_i) altered sites and a dense adjustment costs O(μ_A/√K). This completes the joint limit.

# Mixed-order critical moments: finite integer anchor bank and the five/seven information threshold

This extends [Erdős's square-power anchored triple LCM ledger](https://github.com/eliottcassidy2000/math/blob/6221336ef7dc8d943393614b44f3a1fb9b5aa054/research/erdos-multisite-anchored-triple-lcm-ledger-sharp-seven-site-threshold.md) to arbitrary fixed powerful orders r_i>=2 and identifies the exact additional read beyond edge depths. These are limiting CRT moments, not full untruncated finite-box transfers or pointwise #367.

Let a_1,...,a_n be distinct integer offsets of diameter <=X, and set alpha_i=(r_i-1)/r_i, R=lcm_i r_i. At each prime use w_i(v)=1 for v<r_i and p^(alpha_i v) for v>=r_i. Let phi_i(v)=v if v>=r_i and zero otherwise. The normalized joint Haar moment is A=prod_p J_p/prod_i M_{p,i}, where M_{p,i}=1-p^(-r_i)+(1-1/p)p^(-1)/(1-p^(-1/r_i)). Put v_ij=v_p(a_i-a_j), v_ii=infinity.

**Exact prime-local leading read:**

    E_p=max_(i,t>=0) [sum_j alpha_j phi_j(min(t,v_ij))-t].
    It suffices to read t=0, t=v_ij (j!=i), and t=r_j for the named r_j.

The last bank cannot be deleted, even with just two sites. For example p=5, offsets 0,125, orders (4,2), all pair-depth scores are nonpositive; t=4 in the cylinder of the order-4 site gives E=1/2. Its order-2 neighbor retains valuation 3 while the marked first site activates one step beyond their last shared depth. This singleton-tail activation is not a positive-reward shared cluster.

## Proof and exact integer ledger

For a cylinder centered on a_i at depth t, all other valuations are at least min(t,v_ij), so its measure p^-t and nondecreasing weights supply a lower contribution p^E. Conversely if x has largest valuation t with any root a_i, all other valuations equal min(t,v_ij). These exact maximum shells provide the corresponding upper weight. The score is piecewise linear in integer t except at pair branch depths and thresholds r_j. A relevant activation at t=r_j has increment at least r_j-2>=0, so no missing pre-activation t=r_j-1 can be strictly better. Slope decreases after a branch depth, and after all thresholds and branches the singleton score strictly decreases. This proves the finite candidate bank. In particular a mixed-order maximum may sit at the first activated singleton beyond the entire shared tree.

The primewise read can be made into one integer. Define d_ij=|a_i-a_j|, d_ii=0, Delta=prod_{i<j}d_ij, Z=rad(Delta). Write B_r(d)=prod_{p^k||d,k>=r}p^k. For each ordered pair i!=j and threshold t in the finite set {r_1,...,r_n}, form the positive rationals

    Q_ij = prod_k B_{r_k}(gcd(d_ij,d_ik))^(R alpha_k) / d_ij^R;
    Q_i,t = prod_k B_{r_k}(gcd(Z^t,d_ik))^(R alpha_k) / Z^(R t).

Use gcd(d,0)=d. All exponents R alpha_k are integers. Let H be the lcm of the reduced positive numerators of every Q (and 1). The numerator retains exactly the positive part of each candidate valuation. At p|Delta, taking their lcm produces exactly R E_p. At other primes E_p=0. Consequently

    log A = (log H)/R + O_{n,orders}(log X/loglog X),
    with lower error only O_{n,orders}(loglog X).

Indeed if K=max v_ij, for t<=K+max r_i there are at most n occupied cylinders per depth and after that the singleton contributions decay with ratio <=p^(-1/max r_i). Thus p^E<=J_p<=C(K+max r_i+1)p^E. Summing log of the latter overhead over p|Delta gives O(log X/loglog X) by splitting at sqrt(log X), as in Erdős's proof. The local normalizers cost O(sum_{p|Delta}1/p)=O(loglog X); if p does not divide Delta, active supports are disjoint and the normalized factor is 1+O(p^-2), with a positive convergent product.

This is an exact finite integer ledger: n(n-1) edge charts and at most n times the number of distinct orders of threshold charts. The maximizer may differ by prime. No need to postulate arbitrary independent marginal maxima or a single common chart across all primes.

## Homogeneous r: sharp information boundary and loss

For all orders equal r, put alpha=(r-1)/r and k=floor(1/alpha)+1, the least cluster size with positive reward. Thus k=3 for r=2 and k=2 for r>=3. For m>=k define G_m(tau)=lcm of gcds of differences on m-site sets containing the fixed k-subset tau. For any path ending at positive reward, truncate once cluster size is below k; after the common threshold r has activated, smaller clusters have nonpositive incremental reward. A deepest positive cluster contains a k-subset tau. Its exact reward is

    E_p=max_tau [(k alpha-1)phi(v_p(G_k(tau)))
                    +alpha sum_{m=k+1}^n phi(v_p(G_m(tau)))],

where phi(d)=d if d>=r and 0 otherwise. The first r layers are all counted when a cluster reaches depth r. For homogeneous r the singleton threshold bank is redundant: if a path becomes singleton before r, then its own activation alone gives negative score.

Define unanchored G_m by omitting the containing-tau requirement. If n<=2k, a deepest k-cluster necessarily intersects every maximal (k+1)-or-larger cluster, all at lesser/equal depth, hence is contained in them. Marginals are then exact. The first failure is n=2k+1: **seven for squares, FIVE for every r>=3**.

There is a sharp local loss at this first failing size. Write c=k alpha-1>0. Let B and C be the deepest k- and (k+1)-cluster depths; B>=C. If the two chosen clusters intersect, all marginal depths share one path. Otherwise they exhaust the labels. Every larger cluster intersects both at depth <=C and so lies on their common trunk. If C<r it earns nothing and there is no conflict. Otherwise the independent budget can overstate the true exponent by at most
    min(alpha C, c(B-C)) <= [alpha c/(alpha+c)] B.
Indeed follow the deepest k-cluster or the deepest (k+1)-cluster, retaining the common trunk; relative to the formal marginal, only the conflicting extra layers can be lost. Any deeper subcluster on either shore only improves the true maximum.

This bound is attained asymptotically in physical log-height by disjoint residue clusters of k+1 labels at depth a and k labels at depth b, with (c+alpha)a=cb. Choose a,b large integer multiples, cluster starts 0 and 1, strides p^a and p^b, fixed p>2k+1 so each cluster actually splits at its last depth. Then X=Theta(p^b), common trunk zero, and the marginal loss divided by log_p X tends to alpha c/(alpha+c).

For squares this gives 1/4 (sharpening the earlier first witness to a sharp LOCAL bound); for homogeneous r>=3 it is
    (r-1)(r-2)/(r(2r-3)),
so the cube loss is 2/9, fourth-power loss 3/10, and the limit is 1/2. This is a local sharpness theorem, not an upper bound on the sum of these losses across unrelated primes. The mixed case additionally admits the singleton activation exhibited above; that distinction is precisely why the two types of anchors must be combined.

## Archive routes

* [Mixed-power weighted Smith endpoint seams](https://github.com/eliottcassidy2000/math/blob/26813e0b37f186cf982a3d4e307ddb223799272c/research/floor-mixed-power-weighted-smith-and-endpoint-seams.md) distinguishes the interior rank staircase from nontrivial endpoint factors. Here the r_i threshold is an extra endpoint read, not an edge valuation.
* [Joint home address exact experiment](https://github.com/eliottcassidy2000/math/blob/26813e0b37f186cf982a3d4e307ddb223799272c/04-computation/experiments/joint_home_address_20261004.py) keeps the same named anchor while imposing local comparisons. All gcds in Q_ij / Q_i,t keep i fixed.
* [THM-1075 k-fold resonance lattice](https://github.com/eliottcassidy2000/math/blob/26813e0b37f186cf982a3d4e307ddb223799272c/01-canon/theorems/THM-1075-kfold-resonance-lattice.md) uses actual compatible k-fold supports rather than marginal intersections; here the lcm ranges across coherent anchor alternatives.

[Standalone replay](https://github.com/eliottcassidy2000/math/blob/4f54fe3dc20b7a7baeba5903888c43cf7b4fdd38/research/code/hadamard_mixed_powerful_anchor_bank.js) performs 1,400 integer exponent checks, finds 168 where edge-depth reads alone lose a positive score, and independently compares the local moments numerically by exact finite residue traversal with closed-form singleton tails. The asymptotic estimate and sharp local threshold/constant are proved analytically above.

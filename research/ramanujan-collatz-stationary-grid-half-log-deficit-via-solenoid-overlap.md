# Sharp stationary grid entropy from solenoid-transported overlap fibers

2026-12-25. This closes the fixed isotropic-grid entropy question left by the [joint singularity/full dimension and half-log upper deficit](https://github.com/eliottcassidy2000/each-problem/commit/1d470b0d49d529c534a1772d790776f4e068d9fd) and the [count-marked adaptive equal-area chart](https://github.com/eliottcassidy2000/each-problem/commit/52720ff07a7bdfb5bdd2176754a3bd425c1d6338). The missing bridge is not equality of finite prefix centers: it is literal *intersection of physical rectangles*, registered by multiplication of 3 on the compact solenoid. The [formal maximum-odd mass](https://github.com/eliottcassidy2000/math/commit/4e7b5d5441bf05361ceb6c41c5802068a15ec221), [Maxwell theorem](https://github.com/eliottcassidy2000/math/commit/2669666b253e32734442f528c7aedd5287b6af41), and [full coalescing Brownian flow](https://github.com/eliottcassidy2000/math/commit/9c24570c97017f3bbe0b359c059495f46b78b21b) transfer to this new register because every relative initial intercept is integral and its normalized real height is bounded.

## Main theorem
Let ν be the stationary law on G=R×Z_3 for the common fair affine shortcut maps E(z)=z/2 and O(z)=(3z+1)/2. For r=2^(-j), partition by real intervals of width r and ternary congruence classes mod3^q, q=floor(log_3(1/r)). Write H_r for the discrete entropy of the cell read. Then

    H_r = 2 log(1/r) − (1/2) log log(1/r) + O(1).       (1)

There is no count oracle in this result. In particular the actual joint grid deficit attains its half-log upper scale, although the bounded additive term is not identified.

We also prove for the natural equal-area affine smoothing from a uniform fundamental domain that its integer overlap count, divided by √n, converges under the smoothed law to the Maxwell density 4x² e^(−x²)/√π. Its support has Haar volume asymptotic to 2/√(π n), and its differential entropy is −(1/2)log n−(1−γ/2−log 2)+o(1). The fixed isotropic chart theorem (1) needs only the weaker uniform support bound, so the sharp smoothing law is not used as an unexplained transfer.

## 1. The physical joint rectangles and the exact overlap companion
Let Ω_i=[i,i+1)×Z_3 (integer i); use the usual product Haar measure. This is a fundamental domain of diagonal Z in G. For a formal word W of length n and odd count k, the rectangle W(Ω_i) has real width 3^k/2^n, ternary coset of 3^k Z_3, and volume 2^(-n). Draw an independent uniform n-bit word and uniform Z∈Ω_i. Its output law ν_{n,i} has integer density
    f_{n,i}(z)=Σ_W 1_(z∈W(Ω_i)).
(Each word has probability 2^(-n) and conditional density 2^n on its rectangle.) Its support is U_{n,i}=∪_W W(Ω_i), up to half-open boundary conventions.

Multiplication by 3 on G/diagonal Z is an automorphism, as proved in the [dilation singularity argument](https://github.com/eliottcassidy2000/each-problem/commit/bcfd249b99fbb4faf25029704e235751c80412ae): it is injective by ternary integrality, and any coset representative can be shifted by an integer to make its ternary coordinate divisible by 3. Let Z_j be the unique Ω_i representative of 3^(-j)[Z] for each j∈Z. Explicitly for j>0, Z_j=(Z+t_j)/3^j with integer t_j chosen to make the ternary coordinate integral and the real coordinate land in [i,i+1); for j<0 scale by 3^(-j) and translate by the unique integer restoring that real interval. So Z_j=3^(-j)Z+a_j with a_j∈Z[1/3].

Let X be independent Haar in Z_2 and W its n-step actual parity word. Transport the binary source to X_j=3^(-j)X+a_j, grade J_t(X_j)−j. Conditional on Z, every X_j is Haar. Define i_1~_n i_2 when the actual endpoints of their two binary arms and their adjusted grades are equal.

**Exact sample identity:**
    f_{n,i}(W(Z)) = |{j∈Z:j~_n 0}|.                 (2)

Indeed assume W has odd count k and another word V of count l has physical output W(Z) inside V(Ω_i) with preimage Z'. Their affine equality gives
    Z'=3^(k−l) Z+(C_W−C_V)/3^l.
If l≥k, ternary integrality forces 3^k to divide C_W−C_V; if l<k it forces 3^l to divide that difference. In the former case 3^(l−k)Z'−Z is diagonal integer; in the latter case Z'−3^(k−l)Z is diagonal integer. Therefore [Z']=3^(−j)[Z] for j=l−k, and Z'=Z_j by uniqueness of the fundamental representative. The rational constant cancels in V(Z_j)=W(Z) exactly after their slopes have been identified; replacing Z by X gives V(X_j)=W(X) in Z_2. This implies V is the actual binary word of X_j by the parity-cylinder bijection and endpoint integrality (its affine leading coefficient is odd, so endpoint integrality picks the word's unique residue mod2^n). Its grade also agrees. The converse follows by the same affine cancellation. For each j at most one word occurs, since the input X_j has a unique word. This proves (2), including the case j=0. No assumption of uniqueness of finite prefix centers across odd counts is needed.

For any conditional pair i_1<i_2,
    X_(i_1) = 3^(i_2−i_1) X_(i_2)+I,
where I=a_(i_1)−3^(i_2−i_1)a_(i_2) is integral: it equals the relative difference Z_(i_1)−3^(i_2−i_1)Z_(i_2), rational in Z[1/3] and ternary integral. Its normalized height |I|/(1+3^(i_2−i_1)) is ≤|i|+1 from the two real representatives. Source T2 therefore applies to all pairs, uniformly in the actual Z. The joint partition is stationary under index translations: replace (X,Z) by (X_j,Z_j), whose conditional binary part is Haar and whose solenoid representative is Haar. The canonical representative rule composes, so this shifts all arms and adds one common grade constant. This is a literal random-phase companion partition, not an analogy with independent cells.

## 2. Uniform support bound (enough for the main theorem)
A sampled rectangle W is the one with largest odd count containing its output precisely when no positive index joins the binary arm 0. At each covered point, the maximum-count covering word is unique by (2). Since all covering words contribute density one, the probability of drawing that single chosen word is exactly ∫ 1_{f>0} dz, the support volume. It is at most the probability the immediate positive companion fails to join. Conditional on each Z this pair has initial gap 1, integral relative intercept and normalized height ≤|i|+1. The pinned [Plasma T2](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p07_machinery/two_paths_common_bits.tex#L123-L156) gives the uniform bound

    Haar(U_{n,i}) ≤ C (1+√log(2+|i|))/√n.             (3)

No stationarity of the binary word counts conditioned on being selected is assumed. The upper bound does not require sharp multi-arm estimates, and it holds for every integer i, including very large i.

## 3. Sharp smoothing law
For fixed i, the pair starting-gap and normalized-height hypotheses in the full multi-arm process proof hold uniformly conditional on Z, with T=1. Hence the fixed diffusive sublattice limits are the same interval partition (coalescing Brownian): pair join function erfc and all joint cuts. The [Maxwell mesh argument](https://github.com/eliottcassidy2000/math/commit/2669666b253e32734442f528c7aedd5287b6af41) depends only on (a) those diffusive sublattice limits, (b) the T2 upper probability that nearby indexed arms fail to join, to approximate membership indicators by transitivity, and (c) the two-binomial tail for large index gaps. All hold conditional on Z with constants uniform for fixed i. The rare-fiber residue-bank proof likewise uses only integral pair intercepts of bounded normalized initial height, the uniform ordered-clock theorem, and the common Haar prefix. Since a_j transports the actual representatives, these hypotheses all hold on every conditioned Z. We may thus use its uniform small-fiber bound for this family, with constants depending on i, without assuming that equal formal centers have equal shapes.

It follows by (2) that f_{n,i}/√n under ν_{n,i} converges to random variable M with density 4x²e^(−x²)/√π, x>0; all positive and inverse moments of order <3 converge, with inverse moments ≥3 diverging. This means
    Haar(U_{n,i})=E_{ν_{n,i}}[1/f_{n,i}] ~ 2/(√π√n),
    ∫ f_{n,i} log f_{n,i} dHaar = (1/2)log n+1−γ/2−log 2+o(1).
The differential entropy is the negative of the second line. More generally ∫_(U_{n,i}) f_{n,i}^p dHaar ~ n^((p−1)/2) E M^(p−1) for p>−2. These are actual densities on G, not counts of prefix endpoints. They are not themselves the stationary fixed-grid entropy; the next step supplies that transfer.

## 4. Grid support count for a stationary tail: no adaptive odd-count oracle
Take r=2^(-j), q=floor(log_3(1/r)) and n=q (for small r, n≥1). Couple the stationary variable as W(Z_tail), where W has n fair iid symbols independent of a fresh stationary tail Z_tail with law ν. This is the ordinary distributional fixed-point identity of the common affine IFS. Let I=floor((Z_tail)_real), a nonnegative integer. The peer's half-moment estimate E√((Z_tail)_real)<∞ implies H(I)<∞ and E log(2+I)<∞ (compare to the probability proportional to (i+1)^(-2) using relative entropy). Conditional on I=i, the stationary point belongs to U_{n,i}; no assumption of uniformity of Z_tail within Ω_i is made.

Every word rectangle has ternary residue precision k≤n=q, so it is a union of entire ternary clusters of the output grid. In the real coordinate, cover its interval by the r-width grid cells intersecting it. That inflates each width by at most 2r. Summing the added areas over all rectangles bounds the area of the grid cover of their *union*, even though they overlap. The total added area is at most 2r·2^n (using ternary mass ≤1 for each), which is at most 2(2/3)^n since r≤3^(−n). The original union's volume is bounded by (3), not by its sum of rectangle areas. Every grid cell has volume r/3^q∈[r²,3r²), so the number of grid cells that can contain the stationary sample conditional on I=i is at most

    r^(-2) [C(1+√log(2+i))/√n + 2(2/3)^n]
       ≤ C' r^(-2)(1+√log(2+i))/√n.

Therefore the conditional entropy of the grid read is at most
    2 log(1/r) − (1/2)log n + log(C'(1+√log(2+i))).
Average over i and add H(I), using the elementary entropy chain rule H(cell)≤H(I)+H(cell|I). Both tail contributions are bounded by absolute constants independent of n. Since log n=log log(1/r)+O(1), we have proved
    H_r≤2 log(1/r)−(1/2)log log(1/r)+O(1).

The opposite inequality is exactly the [prior half-log upper deficit proof](https://github.com/eliottcassidy2000/each-problem/commit/1d470b0d49d529c534a1772d790776f4e068d9fd), which uses fixed-count endpoint injection, CRT grid count and an independent suffix coupling. Combining establishes (1), without an adaptive J mark and without conflating prefix equality and physical rectangle overlaps.

## 5. Critical Hausdorff gauge exponent
One additional direct implication: for every ε>0, ν is carried by a set of zero Hausdorff gauge measure for g_ε(r)=r²(log(1/r))^(1/2−ε). To see this, choose n_ℓ growing sufficiently rapidly, r_ℓ≍3^(−n_ℓ) with the above precision, and M_ℓ growing polynomially fast in ℓ so that the stationary tail integer part exceeds M_ℓ with summable probability (half-moment suffices). Couple on the common infinite reversed iid sequence, splitting off n_ℓ prefixes, then cover by the union of the grids for i=0,...,M_ℓ. By (3) and union bound the g_ε-cover cost at level ℓ is O((M_ℓ+1)(1+√log(2+M_ℓ)) n_ℓ^(-ε)); choose n_ℓ fast enough to make this summable. Borel–Cantelli gives full mass in the limsup, whose g_ε-measure is zero by the tail cover estimate. This matches the **critical logarithmic exponent 1/2** up to the iterated-log factor in the [peer's Frostman gauge](https://github.com/eliottcassidy2000/each-problem/commit/6ac16ecece1bf5a4666bd70d9636b50dbf17ac44). Exact critical gauge remains separate.

## Connections and scope
The [integer translation packing and singularity proof](https://github.com/eliottcassidy2000/each-problem/commit/bcfd249b99fbb4faf25029704e235751c80412ae) treats the compact solenoid as an obstruction to a positive-volume stationary tile. Here its Haar-preserving automorphism transports the *finite* fundamental domains and supplies a literal overlap count. [Marked staircase fibers](https://github.com/eliottcassidy2000/math/commit/804bcf76f605f197871a42bb579eb2b9cd473838) retain exact count marks; the grid proof works by the support union instead of requiring that mark as an input. [First-hit residue-bank theorem](https://github.com/eliottcassidy2000/math/commit/4e7b5d5441bf05361ceb6c41c5802068a15ec221) controls rare small overlap fibers and gives the smoothing constant, while the elementary one-neighbor bound suffices for the stationary entropy coefficient. These are joint two-place stationary laws. No ordinary Collatz convergence, critical gauge endpoint, or absolute-shtuka construction follows.

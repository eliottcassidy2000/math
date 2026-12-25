# The stationary half-log grid law extends to every fixed Rényi order >1

2026-12-25. This is a further consequence of the [physical solenoid overlap and stationary-grid entropy theorem](https://github.com/eliottcassidy2000/math/commit/4c0dc83929ef548a87dd9894cee2fdafed6c30ca). The [earlier fixed-count CRT grid estimate](https://github.com/eliottcassidy2000/each-problem/commit/1d470b0d49d529c534a1772d790776f4e068d9fd) can be strengthened from Shannon entropy to all positive finite moments of the rescaled grid density. Use it together with the physical union-volume upper bound; neither separate marginal nor the formal endpoint bank alone would suffice.

Let ν be the stationary common-fair affine law on R×Z_3. At dyadic real width r, put q=floor(log_3(1/r)), V=r/3^q and L=log(1/r). Let f_r be constant ν(C)/V on each grid cell C. For every fixed p>1,

    c_p L^((p−1)/2) ≤ ∫ f_r^p dHaar ≤ C_p L^((p−1)/2),

as r→0. Equivalently Rényi entropy with parameter p satisfies

    H_p(r) = 2 log(1/r) − (1/2)log log(1/r) + O_p(1).

At p=1 the preceding theorem gives the Shannon analogue. In particular the density seen by sampling a stationary point, divided by √L, has uniformly bounded moments of every fixed positive order, and these moments stay bounded away from zero. No limiting distribution or exact moment constants are asserted for the isotropic-grid density.

## 1. Upper bound: sum the fixed-count L^p norms, not their maximum supports

Choose N=ceil(A_p L) for a sufficiently large fixed constant. Take a fair binary word of length N applied to zero, giving endpoint X_N=C/2^N on the diagonal, and let K~Bin(N,1/2) be its odd count. Conditional on a fixed k, distinct words yield distinct integer numerators C. The CRT interval-coset count bounds the number of such endpoints in one grid cell by 2^N V+1. Therefore the grid density g_k of the subprobability P(X_N∈·,K=k) satisfies

    ||g_k||_∞ ≤ 1+2^(−N)/V ≤2,   ||g_k||_1=P(K=k).

It follows directly that ||g_k||_p≤2^(1−1/p) P(K=k)^(1/p). The binomial probabilities satisfy the standard atom bound P(K=k)≤C N^(−1/2) exp(−c(k−N/2)^2/N), uniformly in k,N (central binomial estimate followed by multiplication of adjacent-binomial ratios). Summing the corresponding Gaussian bound yields

    Σ_k P(K=k)^(1/p) ≤ C_p N^((1−1/p)/2).
    ||Σ_k g_k||_p ≤ C_p N^((1−1/p)/2),

by Minkowski. This proof retains the partial probability masses, rather than paying one full uniform density per possible count.

Couple stationary X to X_N by the reversed iid affine prefix and independent stationary tail. Exactly as in the prior peer proof, the probability of real error >r or ternary error >3^(−q) is at most

    C r^(−1/2) m^N + 3^q (2/3)^N,
    m=(1+√3)/(2√2)<1.

The real bound uses the finite half-moment of the stationary tail and the product-slope half-moment; the ternary bound uses 3^(−K). By taking A_p sufficiently large, this bad probability can be O(r^B) for any specified constant B. On the complementary event the stationary grid cell is among the same and at most two adjacent real cells of the X_N grid, with the same ternary residue. Thus its good subprobability density has L^p norm at most three times that of Σ g_k. For bad mass β, its grid density has pth norm power at most V^(1−p) β^p; since V≥r², choose B>2(p−1)/p to make this O(1). Minkowski again proves ∫ f_r^p≤C_p N^((p−1)/2)=O_p(L^((p−1)/2)). Notice that the amount of independent suffix used may depend on p; no uniform-in-p bound is claimed.

## 2. Lower bound: actual stationary mass in a small physical cover

Take n=q, rather than the longer N used for the upper estimate. Fix M large enough that the stationary suffix integer part I satisfies P(0≤I≤M)≥1/2. In the n-step random affine representation of the stationary law, the output conditional on I=i belongs to the union of all physical word rectangles starting from [i,i+1)×Z_3. The solenoid-overlap theorem proves its Haar volume ≤C(1+√log(2+i))/√n and its enlargement by the r-grid costs at most 2(2/3)^n. Union over the finitely many i≤M gives a union of grid cells A_r of Haar volume O_M(1/√L), carrying at least half the stationary probability. Then Hölder on this actual cover gives

    ∫ f_r^p ≥ ν(A_r)^p / Haar(A_r)^(p−1) ≥ c_p L^((p−1)/2).

Combine with the upper estimate. Since Σ_C ν(C)^p=V^(p−1)∫ f_r^p and log V=−2L+O(1), the entropy claim follows. This uses the fixed isotropic grid, not an odd-count oracle.

## Interpretation and limits
This establishes the complete fixed-positive-order Rényi exponent above one; the orders below one require tail control of a different kind, while p→∞ asks for the single largest grid cell and is not settled by fixed moments. It also sharpens the [critical adaptive Fisher/entropy chart](https://github.com/eliottcassidy2000/each-problem/commit/52720ff07a7bdfb5bdd2176754a3bd425c1d6338) in a different direction: there is no count mark here, and higher moments read actual cell mass rather than conditional shape. The [marked frequency observer](https://github.com/eliottcassidy2000/math/commit/628a9d3c441c008439f17af8bb1b1f14e12018c9) supplies a parallel warning that a family of scalar moments need not identify the full named distribution. The [rare-fiber Maxwell smoothing law](https://github.com/eliottcassidy2000/math/commit/4c0dc83929ef548a87dd9894cee2fdafed6c30ca) is exact for a different anisotropic smoothing and must not be substituted for a limiting law of f_r. No ordinary Collatz convergence or absolute-shtuka claim follows.

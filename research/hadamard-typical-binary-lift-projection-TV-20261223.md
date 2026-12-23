# Typical binary-carrier lift bias, exact total variation constant

Shannon's [typical three versus worst-case five](https://github.com/eliottcassidy2000/math/commit/611aa3b9744db3636630939571a14c228d18dcef) raises a related distinction for the [all-alphabet lift kernel](https://github.com/eliottcassidy2000/math/commit/3b56c85db2b0849d145b310f915b4838ef2588e0): stars maximize lift counts, paths minimize them, but how far from uniform is the actual reverse projection on a typical large binary carrier?

Take uniform sharp full-active binary word families with m words. After uniformly labeling vertices, their canonical graphs are uniform labeled Cayley trees (each such tree admits exactly (m−1)! color assignments and 2^(m−1) symbol assignments; the word-family/labeling correspondence is bijective). Put D_v=degree(v), U_v=2^D_v, S_m=sum U_v. Add any FIXED bank of named alphabets q_i>=2, total excess r=sum(q_i−1)>0. If P_m is the uniform sharp law before addition and Q_m is projection of the uniform extended sharp law back to the old bank, then

 ||Q_m−P_m||_TV ~ r sqrt(e−2)/sqrt(2 pi m).

The normalized likelihood ratio obeys
 sqrt(m)(dQ_m/dP_m−1) => N(0,r²(e−2)).
Thus there is a universal typical near-projectivity theorem across all fixed appended profiles of the same total excess, despite large differences between individual base shapes. The constant arises from the conditional occupancy fluctuation, NOT from independent Poisson approximations ignoring total degree.

## 1. Marked Pruefer exact moment

Write D_v=1+X_v, where (X_1,...,X_m) is multinomial of m−2 uniform balls. Then
 E S_m=2m(1+1/m)^(m−2)=2em+O(1),
 Var(S_m)/4=m[(1+3/m)^(m−2)−(1+1/m)^(2m−4)] +m(m−1)[(1+2/m)^(m−2)−(1+1/m)^(2m−4)].
So Var(S_m)/m→4e²(e−2) by the second-order binomial expansions. More generally for any fixed number of named distinct vertices and constants b_v>=1,
 E prod b_v^D_v = (prod b_v)(1+sum(b_v−1)/m)^(m−2),
uniformly bounded for fixed b_v. This provides every fixed moment needed below.

## 2. Exact fluctuation CLT including the conditioning correction

Let Z_i be iid Poisson(1) and Y_i=2^Z_i. Given sum Z_i=m−2, their vector has the required multinomial law. Unconditioned E Y=e, Var Y=e³−e² and Cov(Y,Z)=e. The conditional Gaussian variance is therefore e³−2e²=e²(e−2), not e³−e².

For a self-contained conditional CLT, write g_m(θ,t)=E exp(iθ(Z−1)+it(Y−e)/sqrt(m)). Fourier inversion gives the conditional characteristic as the ratio of integrals of g_m(θ,t)^m exp(2iθ) over θ∈[−π,π] and with t=0. Rescale θ=u/sqrt(m). The second moments give pointwise convergence of the numerator integrand to exp(−(u²+2e ut+(e³−e²)t²)/2). For domination use the two Poisson atoms Z=0 and Z=1, whose phase difference is θ+t/sqrt(m); their positive fixed probabilities bound |g_m|²≤1−c[1−cos(θ+t/sqrt(m))]. For |u|≥2|t|+1 and m large this gives exp(−c' u²) for the m-th power uniformly on the rescaled integration interval. Inside that fixed region the bound1 suffices. Dominated convergence and the elementary Gaussian integral give conditional normal variance e²(e−2). Therefore
 (S_m−2em)/(2e sqrt(m)) => N(0,e−2).
The exact variance bound provides uniform integrability of absolute value.

## 3. Fixed new bank: mixed slot corrections are lower order in L1

For a binary old base, K_H(a)=prod_v (1+a_v)^D_v. In the simultaneous kernel, the allocations in which all r excess units land at distinct OLD vertices contribute
 (r! prod_i q_i)/(2^r) e_r(U_1,...,U_m),
because each occupied slot has local W=1/2 and the color allocation multiplicity is r!/prod_i(q_i−1)!. Since r is fixed, all allocations with a repeated old vertex have support at most r−1 and contribute O_{L^p}(m^(r−1)) for any fixed finite p, by the preceding joint Pruefer moment and Minkowski. Likewise S_m^r−r!e_r(U)=O_{L^p}(m^(r−1)); this sums ordered tuples with at least one repeated vertex. Thus
 L_m=(prod_i q_i)/2^r · S_m^r + O_{L^p}(m^(r−1)).
The mean is asymptotic to (prod_i q_i)e^r m^r, also obtained from the exact ratio of sharp family counts.

Expand S_m^r around its deterministic mean. The remainder divided by m^r is o_{L1}(m^(−1/2)). To see this, on S_m+E S_m≤m^(1+ε) use Taylor's remainder and Var S_m=O(m); choose ε(r−2)<1/2. The complement contributes arbitrarily small powers of m by the uniform bounds on every fixed moment of S_m/m, obtained from the joint moment formula (or Jensen on empirical means). r=1 is exact. It follows that
 sqrt(m)(L_m/E L_m−1) = r(S_m−E S_m)/(2e sqrt(m)) + o_{L1}(1).
The CLT and absolute uniform integrability then yield the stated total variation constant because the projected uniform law has likelihood ratio L_m/E L_m on the uniform old family space. No independence of local degrees across vertices was assumed.

For r=1 this uses the EXACT degree-moment lift law, not a leading approximation. For fixed r>1 the hidden repeated-slot and same-clique effects must be retained for exact finite counts, but are one order lower than the typical fluctuation on the binary base.

## Archive crosswalk

- [Rooted-size-change atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/rooted-size-change): a uniform size change can have nonuniform deletion fibers. Here the exact density tilt is asymptotically quantified.
- [Shared-height common clock](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/shared-height): the fixed Pruefer total changes the variance by precisely e², analogous to the price of imposing a shared rather than independent register.
- [Guarded ternary allocation](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/guarded-ternary-allocation): separate allocations with a repeated physical slot from distinct-slot allocations. With fixed r, the latter dominate; the former retain the exact finite offset.
This also connects Shannon's typical vs worst-case order to a literal near-projectivity result. Growing r with m is a new problem: the formula suggests a sqrt(m) window, but repeated allocations then need an additional analysis, so no growing-bank claim is made. Neither prime randomness nor an unrestricted open conjecture follows.

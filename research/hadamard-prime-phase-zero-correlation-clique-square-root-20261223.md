# Pass182 — near-conference zero-correlation clique has a square-root ceiling
Roots: bounded-cover-rainbow-square-forests-quadratic-cap, artin-named-three-line-clock-fano-seventh-root-mesh, common-grid-peak-versus-parity-balance. Pure mathematics.

Let W be Hermitian with zero diagonal and offdiagonal roots in μ_p for an odd prime p, without assuming a conference square. Join two indices iff their row inner product is zero. If z>=3 indices form a clique Z, pairwise ratio counts are exactly (n-2)/p in each root. Triangle phase products are 1 as in pass176, so gauge all entries of W restricted to Z to +1. Then every pair of rows in Z agrees in phase on exactly h=(n-2)/p-(z-2) columns outside Z. Thus the external n-z columns are an equidistant p-ary word family on z named rows.

Each column must contribute at least z(z-p)/(2p)+r(p-r)/(2p) equal pairs, where r=z modp; by balancing the p symbol counts (convexity of binomial). The actual total is C(z,2)h. Rearranging yields
 z(p-1)[n-(z-1)^2-1] >= (n-z) r(p-r).
Consequently z<=1+sqrt(n-1), independent of p, alongside z<=2+(n-2)/p and p|(n-2). At the square-root equality n=(z-1)^2+1, necessarily p divides z and every external column has all p symbol counts equal. Thus exact equality is a resolvable balanced-block object, not a mere clique count. At the older linear equality h=0, every external column must use distinct symbols, giving z<=p.

Quantitative consequence: write k=floor(min(1+sqrt(n-1), 2+(n-2)/p)) when p|(n-2), else k=1. The zero-correlation graph is K_(k+1)-free for n>=3 (if k<2, the no-edge assertion follows directly). Turán gives at least binom(n,2)-t_k(n) nonzero pair correlations. For p|(n-2), a nonzero ratio count distribution differs from uniform by a nonzero integer vector of sum zero, so its Galois-averaged squared magnitude is at least 2p/(p-1), by character orthogonality: (p sum c_j²-(n-2)²)/(p-1). Therefore the Galois-averaged offdiagonal square energy is at least 4p/(p-1) times this Turán deficit (both orders counted). This is a global lower bound for approximate odd-prime-phase conference matrices. It does not demand any analytic conjecture.

Peer Shannon's universal subsequence renewal illustrates the same distinction: all local comparisons are individually feasible, but the shared physical column must satisfy a joint occupancy budget.

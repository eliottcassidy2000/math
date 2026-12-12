# A sharp short-distance overlap gap extends the moving-half coupon window

2026-12-12. Improves [Gauss's single-cut moving-radius proof](https://github.com/eliottcassidy2000/math/commit/6d16c55a9948e4f33b8b323eb44778fb445fef27). Its uniform overlap loss can be linear, not quadratic, in the gap from half radius.

**Theorem.** At every clock length, uniformly for integer 0<=r<=m/2-m^(23/24), the full relative divisor-corrected Gumbel law remains valid, for iid banks of the same fixed size or Poisson mean 2^m(log N_m+x)/(2m V_r). In particular, the center and proper-period divisor factor are unchanged. This does not reach the bank-size-noise crossover near m/2 minus order sqrt(m log m).

## The exact gap

Write B_u for the intersection size of two radius-r balls with centers at distance u, and q=r/(m-r+1). The sequence B_u is nonincreasing. Indeed align u disagreements in the first m-1 coordinates and compare agreement versus disagreement in the last. For a prefix with distances d_1,d_2 to those centers the difference between the same-last-bit and different-last-bit counts is exactly 1_{d_1=d_2=r}. Therefore

    B_u <= B_1 = V_r - binomial(m-1,r)   (u>=1).

The fraction of outer shell in V_r is at least 1-q by the ratio bound. Thus B_u/V_r<=1-[(m-r)/m](1-q)<=1-cg, where g=1/2-r/m, for an absolute c>0 and all r<m/2. This linear order is sharp as g tends to zero with mg^2 tending to infinity, since the ratio of the neighboring shells near r is q and the typical inner displacement is O(1/g). The actual proof only needs the displayed inequality. Retain Gauss's geometric bound B_u/V_r<=2 lambda^u, with lambda=2 sqrt((r/m)(1-r/m)) and a=-log lambda asymptotic to 2g^2.

## New sparse/dense balance

It suffices to consider m^(-1/24)<=g<=g_0 for a sufficiently small absolute g_0; fixed fractions are already covered by the preceding results. Choose L=ceil((21/20)log m/a), and in a type-d orbit let K count the close shifts at distance <=L including identity. Tail overlap is O(m^-1/20)=o(g). If K>=2, Cauchy–Schwarz and the linear gap give miss exponent at least (1+c' g)d log(2)/K. As in the single-cut proof, the minimum circular gap of the K shifts supplies a witness of gcd <=d/K and distance <=2L. Recording its defect coordinates and cycle-label bits gives the number of words at most exp(O(g^-2 log^2 m))2^(d/K). Thus the sparse bank with K<=d g^3/(A log^2 m) has superpolynomially small total miss probability for a sufficiently large absolute A.

In the dense case physical discrepancies repeat m/d times, so d>=m/L and K≫m g^5/log^3 m. This beats 1000(L+1)^4 throughout the window, so the exact periodic-core theorem applies on the primitive block. The core period e=d/K is O(g^-3 log^2 m), and its physical defect support has size h<=L/2. Its physical stabilizer provides >=(m/e)/h^2 pairwise disjoint translates. A uniform radius-r hit on the core dominates a Bernoulli mask of rate r/m-g/1000 except with probability exp(-Omega(mg^2)), via the same size coupling. Success on a translated defect support requires flipping **at least half** of it, which has Bernoulli probability at least c lambda'^h/sqrt(h+1). Take g_0 small so that -log(lambda')/a<1.005, where lambda'=2 sqrt((r/m-g/1000)(1-r/m+g/1000)). Then lambda'^h≫m^(-53/100), and the expected number of successes among disjoint trials is at least

    c m^(47/100) g^8 /(log m)^(9/2).

This is at least m^(.1366...)/polylog(m), while the log census of all core/defect pairs is O(g^-3 log^2 m)=O(m^(1/8)log^2 m). Consequently a union over every candidate core/defect pair and over the O(1) expected hits per core center costs only a stretched-exponentially small error (the factor 2e centers adds O(log m) to the census logarithm). A short hit therefore also pays for the entire dense bank.

## No further cutoff limits

For clarity, the assembly with the Gauss cutoffs R=m^(1/4), J=ceil(10 log m/a) remains valid. All repaired core periods are below R. For K=1 and d>R, the union has relative volume 1-O(m^-1/20); words with a second center within J have at most 2^(d/3) exp(O(J log m)) possibilities by the primitive mismatch-cycle record, so these have negligible aggregate miss probability. The kept orbits have internal separation >J and relative volume 1-O(m^-8). Their intermediate-period miss bound is m^(-c+o(1)) by log-convexity of m^(d/m)/d. Short sites can be trimmed and independently restored: the CRT-grid bound m/max(d,d') (or even m/R^2) and geometric decay make their shared intensity stretched-exponentially negligible. The short product is m^(-o(1)).

For full regular orbits remove those within sqrt(m) of a short center, an exp(o(m)) bank with negligible misses. For each remaining fixed tuple, conditioning on its misses deletes short-bank intensity at most exp(O(R)-Omega(g^2 sqrt(m)))=o(m^-A) for every A. Within the full bank, adjacency at separation <=J/2 gives local degree exp(O(J log m)). A nontrivial component has two centers' classes with union at least (1+cg-o(g)) times one full-class volume, because distance >J permits only one close partner per center and all far overlaps are negligible. This pair buys a factor exp(-Omega(mg)) beyond the cluster-anchor union bound. It dominates exp(O(J log m)). Cross-component overlaps are negligible in the missed-set exponent. The conditional bulk factorial moments, the relative divisor product, and the exponential-size Poisson bracketing now proceed as in the original proof. These estimates all hold uniformly in the displayed window.

Archive connections: [Fourier–Toeplitz packet dual](https://github.com/eliottcassidy2000/math/commit/7be4914334492633231e29c7c683486fbeb0e797) suggested isolating the leading loss before summing a tail; [Morse moves on the tournament hypercube](https://github.com/eliottcassidy2000/math/commit/834c47d5517c0e25cba42787ace910fb3ea9d2db) suggested a one-bit switch to compare all distances; [Schläfli's spherical/flat pivot](https://github.com/eliottcassidy2000/math/commit/a1823657e3bf92ad9d7a25142ddabebd0c2219f0) suggested tracking the vanishing deficit from the critical boundary rather than assuming a fixed gap.

# The complete finite-saddle staircase for the log-totient tail

Let T_P=Σ_(p>P) B_p log(p/(p−1)), with independent Bernoulli probabilities 1/p. Put L=log P, ℓ=log L. This extends [Euler's growing threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796927903630379) and [Parmenides's second saddle](https://app.slack.com/archives/C0CR5PHT4LR/p1796927972582969). It concerns the Bernoulli tail, not a solution of Erdős #50.

## Every fixed transition and its marks

Fix 0<a<C, and let aℓ≤j≤Cℓ be integer. Define the visible count K from primes P<p≤P L^10. For each fixed positive integer r the contribution at K=j+r is
```
W_r = e^r r^(j+r) / [((j+r)!)² L^(j+r)]
```
times 1+O_(a,C,r)(1/j); in fact multiply W_r by
```
1+(r²−r)/(j+r)+(r−2r²+r³+r⁴/2)/(j+r)²+O_r(j^(−3)).
```
There is an R=R(C) such that counts r>R contribute exponentially little in ℓ relative to W_1. Hence the entire tail is asymptotic to the sum of these finitely many weights, uniformly on [aℓ,Cℓ].

If j/ℓ→c away from a transition, the unique winning r maximizes −r+c log r on positive integers, and the conditional count concentrates at j+r. Adjacent r,r+1 compete at c=1/β_r with β_r=log(1+1/r). The actual transition center is
```
j_r* = [ℓ+2 log ℓ−2 log β_r−1−log(r+1)]/β_r−r+o(1).
```
Indeed W_(r+1)/W_r=e(r+1)(1+1/r)^(j+r)/(L(j+r+1)²). When j−j_r* stays bounded the ratio is exp(β_r(j−j_r*))(1+o(1)); all other counts have negligible weight. This is an entire staircase of two-way transitions, with no nonadjacent competition at finite c.

Given K=n=j+r and that the total exceeds j, order the visible jumps uniformly at random and put x_i=1−P/p_i. In log-totient units the overshoot above j differs negligibly from x_0=r−Σx_i. The joint deficit law is approximated by the tilted simplex below; stated at a grid of mesh L^(−30), it differs in total variation by o(j^(−M)) for each fixed M, if the degenerate overflow cells are discarded, as justified below. The continuum law itself differs from the uniform simplex only by 1/(en) times r + o(1/n) in total variation. In particular n x_0/r tends to Exp(1) independently of the point process Σ_i δ_(n x_i/r−log n), which tends to Poisson intensity e^(−v)dv. The largest deficit after this normalization is Gumbel. Across a transition these statements hold conditional on either count, with its corresponding r.

## Reducing actual prime probes to marked simplexes

Use η=L^(−10) and u=P/p. The moment at 1/(3η) of the sub-η jump sum is exp(O(1/L)): each summand below the cutoff has scaled log size ≤2η, and the sum of its weighted sizes is O(η/L) by partial summation. Its probability of exceeding L^(−4) is exp(−Ω(L^6)). A visible true log jump differs from u by O(1/P) uniformly, so for K=O(ℓ) these errors are negligible. Counts K≤j−1 are impossible off that sub-η error. At K=j, exceeding j forces total visible deficit <2L^(−4); the resulting box probability is at most O(L^(−j) (4 L^(−4))^j/(j!)²), negligible against W_1.

On the visible interval [η,1], the effective [prime number theorem](https://arxiv.org/abs/2204.01980) and partial summation replace the Bernoulli odds in each cell of a grid of size comparable to L^(−30) by du/(L u), with uniform relative error O(ℓ/L)+O(L^A exp(−c√L)). Choose a grid with equal-width cells up to endpoints to avoid arbitrarily short end cells. Indeed the exact comparison density is 1/[u(L+log(1/u))], and in these cells the corresponding prime intervals have relative length at least a fixed power of L^−1. For exactly k visible primes multiply the ordered odds product by 1/k! and by the probability of no visible prime, 1+O(ℓ/L). Repeated indices can be added with absolute error bounded by k² max_p(1/(p−1)) times the total odds to power k−1, divided by k!; the saving 1/P dominates all displayed saddle scales. The cell boundaries alter the total deficit by O(k L^(−30)).

In the truncated deficit simplex Σx_i<r+t, t=±2L^(−4), at most 2r+1 coordinates can exceed 1/2. Integrate each such coordinate against its O(ℓ) logarithmic mass and bound the other factors by exp(2(r+t)). Choosing the exceptional coordinates and integrating the remaining simplex gives, for k=j+r and r=O(log ℓ),
```
I_(k,r) ≤ exp(O(r log ℓ)) r^k/k! .
```
Relative to W_1, the resulting contribution has log at most −(r−1)ℓ+j log r+O(r log ℓ). This is exponentially small for r≥R(C) within that range. For r≥D(C) log ℓ the factorial-moment bound with visible mean O(ℓ/L) already gives exponential negligibility even if all such outcomes exceed j: the crude lost factors cost O_C(ℓ log ℓ), whereas raising the count costs at least (r−1)ℓ. For fixed r the same exceptional-coordinate argument restricted to at least one coordinate above 1/2 saves an exponential factor: the remaining simplex has radius at most r−1/2+|t| and the number of logarithmic factors is bounded. This holds relative to r^k/k!, also for a uniform simplex. On max x_i≤1/2 the product weight is ≤exp(2(r+|t|)), and moving the boundary through the grid and the small jump displacement costs relative O_r(k L^(−4)). These comparisons apply to all unions of marked grid cells uniformly, by sandwiching their masses on the same boundary strip. Thus the conditional marked-grid approximation and the claimed uniform saddle estimates follow.

## Exact marked tilt and the first correction terms

On the uniform n-dimensional simplex of radius r let (x_0,...,x_n)=r(Y_0,...,Y_n) with Y Dirichlet(1,...,1). The normalized density of the deficit tilt is proportional to exp(R), where
```
R = Σ_(i≥1) [−log(1−rY_i)]−r
  = −rY_0+(r²/2)ΣY_i²+(r³/3)ΣY_i³+… .
```
For r>1, use the original cutoff x_i≤1−η, as the untruncated product would be singular there; its part max x_i>1/2 is exponentially negligible as shown above, and all expansions on the remaining sector are uniform. The Dirichlet identity E∏Y_i^b_i=∏b_i!/(n+1)_(Σb_i), for nonnegative integer exponents and rising factorial, gives
```
E R=(r²−r)/n+(r−3r²+2r³)/n²+O_r(n^(−3)),
E R²=(r⁴−2r³+2r²)/n²+O_r(n^(−3)).
```
Here E R and E R² can be evaluated on the regular sector only for r>1. Errors in expanding the exponential follow from E(Y_0+ΣY_i²)^k=O_k(n^−k), the logarithm estimates on x_i≤1/2, and exponential negligibility of the complementary sector. This gives the two coefficient corrections above.

At r=1 the uncut tilt is integrable for n≥2, and E R=0 **exactly**: E[−log(1−Y_i)]=1/n by the Beta(1,n) marginal. Consequently the continuum Euler integer constant A_(n−1) is strictly larger than e/(n!)² by Jensen. Its more precise expansion is
```
A_(n−1) = e/(n!)² [1+1/(2n²)+1/(6n³)+O(n^(−4))].
```
For details, put R_1=−Y_0+ΣY_i²/2 and R_2=ΣY_i³/3. Dirichlet moments give
```
E R_1² = 2/(n+1)_2 − 2n/(n+1)_3 + (n²+5n)/(n+1)_4
       = n^(−2)+n^(−3)+O(n^(−4)),
E R_1 R_2=O(n^(−4)),
E R_1³=−2n^(−3)+O(n^(−4)).
```
Terms involving R−R_1−R_2 are O(n^(−4)) in E R² and E R³. The fourth exponential remainder is O(n^(−4)): on max Y_i≤1/2 use the fourth moment bound; otherwise at most one coordinate is above 1/2 and tilt costs at most a constant times (1−Y_i)^−1, integrable with exponential decay by the Beta marginal. This proves the displayed expansion.

Finally the exponential representation Y_i=E_i/ΣE (independent unit exponentials) gives nR→r²−rE_0 in L¹ on the regular sector, with uniform integrability from the second moments. After normalizing the tilt, n(dν/dμ−1) has L¹ limit in this coupling r(1−E_0). Thus TV is r/(en)+o(1/n), and the first correction to expectations of any bounded continuous overshoot test f is n^−1 r E[f(E_0)(1−E_0)]+o(1/n). The same representation gives asymptotic independence of the overshoot and the extremes: E_0 is independent of the other exponential variables, and replacing n/ΣE by 1 changes the largest scaled coordinate by o_P(1), since max E_i=O_P(log n). Independent exponential counts above moving thresholds yield the advertised Poisson process. The arithmetic grid error is much smaller than 1/n and does not erase these marks.

# 14.7% linear-duration mode via the full first-residue bank

2026-12-25. Extends [7.6% certificate](https://github.com/eliottcassidy2000/math/commit/2fa3941f7935ab90085c29e3f1710a05d1159a0f) and [Shannon's 10.2% first-digit certificate](https://github.com/eliottcassidy2000/each-problem/commit/b6abcdae234c7a31506c3da0a6d6b708b6bbb777). For geometric positive gaps G_i, S_k=sum G_i and R_k=sum_{i<=k}3^(i-1)2^(-S_i) mod 3^k, the unique mode of R_k conditional on S_n=2n is -1 for **every n>=10^9, 1<=k<=147n/1000**.

Use w*=27/50, U=17/10, retained excess E=40 and depth K=214. As in the prior enumeration, the 5,551,146 retained vertices have maximum depth 47, so all retained counts and first-excess crossings are unchanged for K=214. In each first-residual-digit bank b=1,2, retain the exact excess histogram for the argument c=(2^e b-y) mod3. By convention rows below are b=1,c=0,1,2 followed by b=2,c=0,1,2:
    0: 1, 0, 0, 0, 0, 0, 1, 1, 2, 2, 3, 4, 8, 13, 19, 24, 27, 61, 85, 120, 189, 274, 419, 640, 929, 1405, 2102, 3168, 4805, 7123, 10631, 16038, 23996, 36034, 54414, 81140, 121911, 183026, 274106, 411619, 615835
    1: 0, 0, 1, 0, 0, 0, 0, 0, 1, 3, 4, 4, 6, 14, 22, 21, 39, 49, 80, 132, 178, 259, 416, 610, 965, 1404, 2099, 3257, 4782, 7102, 10769, 16068, 24048, 36263, 54015, 81286, 121723, 182637, 274636, 410606, 617286
    2: 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 3, 6, 8, 9, 13, 25, 39, 48, 86, 124, 193, 295, 418, 606, 928, 1379, 2128, 3148, 4715, 7165, 10656, 16008, 24046, 36126, 54109, 81392, 121955, 182747, 273979, 410770, 617054
    3: 0, 0, 0, 0, 1, 0, 1, 0, 2, 3, 3, 4, 8, 14, 13, 21, 39, 49, 86, 132, 193, 259, 418, 610, 928, 1404, 2128, 3257, 4715, 7102, 10656, 16068, 24046, 36263, 54109, 81286, 121955, 182637, 273979, 410606, 617054
    4: 1, 0, 0, 0, 0, 1, 1, 1, 2, 2, 3, 6, 8, 9, 19, 25, 27, 48, 85, 124, 189, 295, 419, 606, 929, 1379, 2102, 3148, 4805, 7165, 10631, 16008, 23996, 36126, 54414, 81392, 121911, 182747, 274106, 410770, 615835
    5: 0, 0, 1, 0, 0, 0, 0, 1, 1, 2, 4, 4, 6, 13, 22, 24, 39, 61, 80, 120, 178, 274, 416, 640, 965, 1405, 2099, 3168, 4782, 7123, 10769, 16038, 24048, 36034, 54015, 81140, 121723, 183026, 274636, 411619, 617286

These integer histograms are reproduced by the prior tree recursion; at each vertex increment row 3(b-1)+((2^e*b-y)%3) at index e, using nonnegative mod3. The two first-omitted-edge counts at e=41,42 are 1850049, 1850175.

### Global uniform tilt
For all w in [1/2,w*], induct simultaneously on depth. Let W(w) be the total retained tree weight (counts above); its omitted weight from depths <=K is at most
    Cross(w)= KU (1850049 w^41 + 1850175 w^42)/(1-w²).
Each first omitted child has positive depth and remaining continuation depth smaller than the induction depth; every such continuation mass is <=U. As before, there are <=K possible remaining depths.

For d>K split at t=(21/4)d so e=t-d=(17/4)d. At fixed d,t the number of vertices is <=(d+1)2^t/(2*3^d). At w=w*, summing the geometric factor (2w)^e up to floor(17d/4) bounds the short-duration total by
    [w/(2w-1)] (d+1) A^d,  A=(2/3)(2w)^(17/4).
For longer duration multiply by (3/2)^(e-17d/4)>1 and drop all integrality restrictions on gap lists; their total is <=B^d with B=(1-3w/2)^(-1)(2/3)^(17/4).
Exact rational fourth-power inequalities give A<.925 and B<.940 at w*. Every omitted contribution is nonnegative increasing in w, so the bounds at w* apply uniformly. With D=K+1,
    Tail <= [w*/(2w*-1)] .925^D [(D+1)/(1-.925)+.925/(1-.925)^2] + .940^D/(1-.940).

For a first departure b, v=-1+3^r b/2^r and h=k-r, the argument of each y in the common-prefix tree formula has residue c. Its mass <=C_h(w) times g(c), where g(0)=0, g(1)=w, g(2)=1, by the halving recurrence and induction. Consequently every competitor in bank b has ratio at most K_b(w)+Cross(w*)+Tail, with K_b(w)=retained sum a^e*g(c) (here a=w). This is a uniform bound even if the same depth has no small integer representative. Multiples of 3 vanish and v=1 mod3 costs <=w.

Exact rational computations at w* (displayed rounded down) are:
    W=1.671068931369
    K_1=.415077145328
    K_2=.974553379055
    Cross=.015611427568
    Tail=.001107472149
    W+Cross+Tail=1.687787831087 < U=1.7
    K_2+Cross+Tail=.991272278773 < .992.
The same smaller-depth estimate bounds the omitted weight in both C_k and K_b. This proves all tilted masses <=U, leader mass >=1, competitor ratio <=.992. Unlike the three-vertex cutoff, the full phase bank captures *all* lost and discounted mass.

### Physical duration comparison
For t=n/(2n-k-1) the one-sided exact normalized likelihood error is <= U/(2n) max_e e²(t/w*)^e, by the product proof in the prior 7.6% certificate. When n>=10^9,k<=147n/1000, t/w*<= (10^9/1852999999)/(27/50)<.9994. Hence max_e <=1/(.0006)^2 and the error is <.002362, less than the leader's absolute gap .008. No error needed on the competitors since the likelihood is <=(2t)^e termwise. This proves the advertised finite range.

This is still a named prefix distribution, not the n-digit constrained problem or Collatz convergence. A two-residual-digit tree bound can use the actual tilted D_2(w,v)/C_2(w) only when its normalization is justified at longer residual depth; upper bounding via all prefix continuations is safe but may lose a factor. The next decisive step is a multi-digit normalized comparison without that loss.

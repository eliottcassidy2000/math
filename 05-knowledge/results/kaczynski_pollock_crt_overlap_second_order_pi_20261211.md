# The Pollock CRT overlap has a second term: a discrete offset minus πc/2

The [CRT-bank bias law](https://app.slack.com/archives/C0CR5PHT4LR/p1796972228293689) gives the leading overlap with uniform 2√(cp), p=2^(−J), when the normalized quadratic-line weights decay as c/n². Its next term separates the discrete placement of the first line from a genuine two-line collision correction.

Precisely, take positive weights indexed n=0,1,… with sum one and
 w_n=c/(n+a)²+O((n+1)^−4),   c,a>0.
Let B_n be independent Bernoulli(p), D=p^−1Σ_n w_n B_n. Then as p↓0,
  E min(1,D)=2√(cp)+p[1/2−a−πc/2]+o(p).
For the one-sided fixed Pollock wheel a_parameter=2+nL, the weight denominator sqrt(8a_parameter^4−5a_parameter²+2) gives exactly this hypothesis with offset a=2/L. The CRT interpretation still uses X→∞ and then large primes at fixed J first, as in the input; no uniformity in arithmetic modulus is inferred.

Let u_n=w_n/p, cap(x)=min(1,x), R=√(c/p). The individual capped bill is p Σ cap(u_n). For the pure shifted inverse square model let K be the number of n≥0 with n+a≤R. Use
 Σ_(n≥K)(n+a)^−2=(K+a)^−1+(1/2)(K+a)^−2+O((K+a)^−3).
Then K+R²Σ_(n≥K)(n+a)^−2=2R+1/2−a+O(1/R), the rounding displacement canceling between the two parts. Replacing the exact inverse-square model by the stated weights changes the sum by O(R^−1): all n below a fixed fraction of R are capped identically for small p, and above that point p^−1 times the total O(n^−4) error is O(R^−1). Positivity ensures any fixed early weights cap eventually.

Now subtract the *overcount* F=Σ cap(u_n)B_n−cap(Σ u_n B_n). For two active lines it is Δ(u,v)=cap(u)+cap(v)−cap(u+v). Adding any new active weight z increases F by at most cap(z) times the sum of the previously active capped weights. Indeed if the previous uncapped sum S is ≥1, this is immediate; if S<1 and z≤1 use max(0,S+z−1)≤Sz, and if z≥1 the increase is S. Thus deleting all weights u_n≤ε changes E F by O(p√ε), using p² times the product of their capped sums O(R√ε) and O(R). The same argument applies to the pair corrections involving a deleted line. For fixed ε, the remaining O_ε(R) candidates have total contribution from three or more active lines bounded by O_ε(p³R³)=O_ε(p^(3/2)); both the overcount and its pair approximation are bounded by the number of active pairs on that event. Therefore
  E F = p² Σ_(i<j) Δ(u_i,u_j) + o(p).
To justify the little-oh, take p→0 at fixed ε and then ε→0 by the previous uniform truncation estimate. The pair sum is asymptotic to (R²/2) times the integral of Δ(1/x²,1/y²) over x,y>0 by Riemann summation, with the same tail domination.

That integral equals π. The regions both x,y≤1 and exactly one ≤1 contribute 1 and 2. For x,y>1, write t=sqrt(1−x^−2). Integrating y up to 1/t gives (1−t)², and ∫₁^∞(1−sqrt(1−x^−2))² dx=π−3 by the elementary antiderivative 2x+1/x−2sqrt(x²−1)+2 arccos(1/x). Hence E F∼π c p/2. Subtract this from the individual capped bill to get the asserted second-order overlap.

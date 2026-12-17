# Exact response of the Pascal factorial multiplier to a marked slack

The [exact optimal Pascal-bank amplitude](https://github.com/eliottcassidy2000/math/blob/f4012e8664443f2b4a113e5fefb04687bbe19e33/research/gilbreath-pascal-bank-exact-factorial-constant.md) is determined by a single singular coefficient. The same ODE gives a positive response kernel for changing a particular binding step. The factorial exponent does not measure how strongly a delayed slack affects the outcome.

Keep y_1=1, y_2=2, and modify the growing Pascal recurrence to
    y_(n+1)=n y_n+1−D_n+epsilon_n,  n>=2,
where D_n is the signed binomial transform of the preceding gaps. Assume epsilon_n is at most exponentially large, so its exponential generating function is entire. Put a=1/e, b=1−a, and J(w)=sum_{j>=1} w^j/(j j!). If A is the original amplitude for y_n/[(n−1)! n^(−a)], the new amplitude is exactly

    A + sum_{N>=2} epsilon_N K_N,
    K_N = [1/(Γ(b)(N−1)!)]
           integral_0^1 (1−w)^(N−1) exp(−a J(w)) w^(b−1) dw.

In particular K_N>0, and the sharp factorial scale of a single unit slack is

    exp(−aJ(1))/Γ(N+b) <= K_N <= 1/Γ(N+b),
    K_N = [1−ab/(N+b)+O(N^(−2))]/Γ(N+b).

Both the location and size of a binding slack are retained. A later unit slack costs about 1/N times the amplitude effect of a unit slack just one step earlier.

**Proof.** With F(z)=sum y_n z^(n−1)/(n−1)!, the modified ODE has extra forcing sum epsilon_N z^(N−1)/(N−1)!. Variation of constants multiplies that forcing by (1−z)^(b−1)/E(z), with E(z)=exp(a[J(1−z)−J(1)]). The singular coefficient is its integral from 0 to 1 times E(1). Dividing by Γ(b) and putting w=1−z gives K_N. Convergence follows directly from exponential growth and the reciprocal Gamma bound.

For its asymptotic, divide the integral by Beta(b,N). It is the expectation of exp(−aJ(W)) for W with density proportional to w^(b−1)(1−w)^(N−1). The weight lies between exp(−aJ(1)) and 1. Since exp(−aJ(w))=1−aw+O(w²) uniformly on [0,1], the first two beta moments b/(N+b) and b(b+1)/[(N+b)(N+b+1)] give the expansion with a uniform remainder. The identical moment argument transfers all Taylor terms if more inverse powers are wanted.

For nonnegative slack, the amplitude can only increase. For signed forcing no factorial singularity remains exactly when A+sum epsilon_N K_N=0: subtracting the singular branch leaves the entire particular solution, by integrating Taylor terms against w^(b−1) at w=0. This cancellation is a statement about the recurrence, not a claim that signed gaps remain legal in the optimization problem.

The result is an exact input-bank sensitivity law; it does not bound actual prime occurrence or verify the Gilbreath conjecture.

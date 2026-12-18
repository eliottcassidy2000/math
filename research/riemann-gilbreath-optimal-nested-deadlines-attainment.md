# The optimal nested-deadline constant is attained

[Euler's universal lower bound](https://github.com/eliottcassidy2000/math/blob/467d0590436db6c892ab01cc61e71750af3b9940/research/gilbreath-nested-deadlines-sharp-universal-competitive-ratio.md) gives 3/[8(log 2)^3] as the infimum of the limsup, and [fixed nonlattice splits](https://github.com/eliottcassidy2000/abstract-structures/blob/a58000dba4352cdb76e1ba1fc50cfc28e0c6e817/abstract-concepts/gilbreath-deadline-nested-nonlattice-insertion.md) approach that number without attaining it. Here one explicit longest-gap strategy has an ordinary limit equal to the infimum.

Normalize the log span to length one. At the j-th split along any root-to-leaf address, split in proportions
```
p_j = 1/2 + 1/(8 sqrt(j)),      q_j = 1-p_j.
```
Always split a longest current interval, using its own depth to choose the proportions. Break ties arbitrarily. Thus the splitting bias tends to zero, but the cumulative squared bias diverges. If the resulting n gap lengths are l_i, then
```
lim_(n→∞) n² sum_i l_i³ = 3/[8(log 2)^3].
```
This is attainment by one nested menu, not a sequence of fixed-ratio strategies.

## Size-biased path and phase mixing

Take a uniform point of the original interval and follow its nested address. The log-length decrements X_j are independent, with values -log p_j,-log q_j and probabilities p_j,q_j. Put h=log 2 and D_j=X_j-h. Then |D_j|=O(j^(-1/2)), E D_j=O(1/j), and Var(D_j)=O(1/j). For every nonzero fixed integral m, the modulus of the m-th circular Fourier factor is at most 1-c_m/j eventually: its squared modulus is
```
1 - 4 p_j q_j sin²(pi m log(p_j/q_j)/h),
```
and log(p_j/q_j) is asymptotic to 1/(2 sqrt(j)). Independence therefore makes S_n=sum_(j<=n) X_j equidistributed modulo h, in the sense of convergence in law to uniform. This argument needs no irrationality condition on any individual ratio.

## Threshold overshoot

For a log threshold t let N be the first index with S_N>=t, and U_t=S_N-t. It is the overshoot of the size-biased leaf after all intervals longer than exp(-t) have been split. Write n=floor(t/h), M=ceil(log² n). With probability tending to one N lies between n-M and n+M: for each endpoint depth k, E(S_k-kh)=O(log k) and Var(S_k-kh)=O(log k), so Chebyshev and monotonicity suffice. On this window the total absolute discrepancy from spacing h is O(M/sqrt(n))=o(1), deterministically. Consequently U_t differs by o(1) from the representative of S_n-t modulo h in [0,h), except on a set of probability tending to zero. To justify wrapping, exclude any fixed small neighborhood of the endpoints on the circle; the crossing then agrees with the shifted h-grid for sufficiently large t. The equidistribution above bounds the probability of the excluded neighborhood uniformly in the translating phase -t. Let that neighborhood shrink. Thus U_t converges in law to Uniform[0,h], and all its exponential moments used below converge, since the decrements are bounded.

## Gap statistics at all budgets, including ties

Let A(t) be the threshold leaf count and B(t) the sum of cubed leaf lengths. For the uniform point in a size-biased leaf, its length is exp(-t-U_t). Hence
```
A(t) e^(-t)  = E exp(U_t)  → (exp(h)-1)/h = 1/h,
B(t) e^(2t)  = E exp(-2U_t) → (1-exp(-2h))/(2h) = 3/(8h).
```
An intermediate longest-first partition can differ from this threshold partition by splitting just some of the leaves of length exp(-t), where exp(-t) is its current maximum. The total length of tied leaves in the threshold partition is exactly P(U_t=0), tending to zero because the limiting overshoot law has no atom there. Thus their count is o(exp(t)) and their total cubed length is o(exp(-2t)). Partial splitting of this tie class changes neither limit. The current maximum tends to zero, since all split fractions are bounded away from one and there are only finitely many tree vertices longer than any prescribed cutoff. The product of the two limits (squaring the count factor) proves the ordinary limit along every n.

Finally the loss in deadline capacity is a fixed positive constant times the sum of cubed log gaps, to relative error tending to zero, by the [log-gap kernel expansion](https://github.com/eliottcassidy2000/math/blob/7bb1675c9f0d5c87a638599922ec2b3d1c2d992b/research/riemann-gilbreath-deadline-log-geodesics.md). Therefore the same number is the attained ratio to the exact optimal loss at each budget. An exactly dyadic split freezes the log phase instead; the slowly vanishing bias supplies phase mixing without a limiting split penalty. Nothing here assumes or estimates the law of actual prime gaps.

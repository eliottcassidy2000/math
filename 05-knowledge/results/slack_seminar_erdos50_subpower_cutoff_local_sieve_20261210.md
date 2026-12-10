# The Erdős 50 finite tangent survives every subpower prime cutoff

December 10, 2026. Extends [Euler's local mass-budget cutoff](https://app.slack.com/archives/C0CR5PHT4LR/p1796938160652169). Let W=sum_p X_p w_p with w_p=log(p/(p−1)) and independent Bernoulli X_p of mean 1/p. Write μ=Law(W), ν_y=Law(W_y) after retaining primes <=y, and B_s=[x−s,x+s]. Set L=log(1/ε). For **any cutoff with log y~L**, the following are equivalent, with the same finite nonnegative slope c:

1. The true measure has the flat tangent ε^−1 μ(x+ε·) → c Lebesgue measure locally.
2. The finite measures ε^−1 ν_y(x+ε·) have that flat tangent. No supplementary centered mass hypothesis is needed.

For example the cutoff can be y=ε^−1 exp(−sqrt(L)), far below the scale where the mean discarded displacement is o(ε). This reduction does not establish absence of positive finite derivatives.

## The remove-one-prime inequality

For any interval I and any prime p, independence gives
```
P(W∈I, X_p=1) ≤ μ(I−w_p)/(p−1).
```
Indeed μ(I−w_p) includes the event X_p=0 with the appropriate value of W−X_p w_p. Thus a union bound for the primes in any dyadic band [P,2P] bounds the mass lost from B_s by
```
sum_(P≤p≤2P) μ(B_s−w_p)/(p−1)
 ≤ C_0 [min(1,sP)/log P] μ(B_(s+C_0/P)).
```
To see the last assertion, integrate against μ. For each target z, the condition z+w_p∈B_s restricts p to an interval of length O(sP²) because |w'(u)|=1/(u(u−1)); clip this length at P. The target z must lie within s+O(1/P) of x. For s>=ε and P>=y/2, the enclosing prime-window length min(P,sP²) has log bounded below by a fixed positive multiple of log P, since log y~L. The interval form of [Montgomery–Vaughan Brun–Titchmarsh, Theorem 2](https://www.cambridge.org/core/journals/mathematika/article/abs/large-sieve/2B0269C6D6662EED351C6C06AA8D62ED) supplies the displayed bound (no asymptotic theorem on short intervals). The same bound works for a band cut off at either end or an interval I contained in B_s.

## Cheap local transport, in both directions

Put Y=max(y, ε^−1 L²), δ=ε/sqrt(L). For T_Y=W−W_Y, set λ=3L/δ. Then λ/Y=O(L^−1/2), and
```
log E exp(λ T_Y) ≤ O(λ sum_(p>Y) p^−2) = O(λ/Y).
P(T_Y>δ) = O(ε³).
```
The quiet event E={no X_p=1 for y<p≤Y, T_Y≤δ} depends only on the discarded primes. Its probability tends to one because the total sum of p^−1 across this range is O((1+log(Y/y))/log y)=o(1), by summing dyadic bands. Write κ=(1+log(Y/y))/log y. On this event the displacement is ≤δ.

For any ε≤s≤r, if M bounds μ(B_u)/u at radii u≥ε, the preceding band bound controls the mass in B_s on E^c by
```
O(ε³) + O(M κ s).
```
For each band this is the elementary inequality min(1,sP)(s+C_0/P)≪s, followed by summation. In particular a finite derivative gives a uniform M, then independence of the quiet event implies ν_y(B_s)≤μ(B_(s+δ))/P(E)≪s+ε.

For the converse, use the freedom to choose a different cutoff at each radius. Flatness at scale s implies ν_(y(s))(B_(2s))≤C s for all small s. For each fixed ε define M_ε=sup_(u≥ε) μ(B_u)/u, initially ≤1/ε. For each radius ε≤s≤r/2, now run the local estimate and coupling at scale s itself, with cutoff y(s), quiet event E_s and displacement δ(s)=s/sqrt(log(1/s)). This gives
```
μ(B_s) ≤ ν_(y(s))(B_(s+δ(s))) + O(s³) + C_1 M_ε κ(s) s.
```
For s>r/2 use μ(B_s)/s≤2/r. Take r sufficiently small so C_1 sup_(s≤r) κ(s)<1/2. Taking the supremum yields M_ε=O(1). This bootstrap requires no regularity of μ and no bounds for a single truncated law away from its own matched scale. It also works if the tangent is only assumed along dyadic scales: apply the corresponding bound at the next larger dyadic radius, with at most a factor-two cost, and use the coupling to transfer the dyadic tangent. A common dyadic tangent implies the full tangent by bounded changes of scale and approximation of interval endpoints. The complement of E then has only o(ε) mass in any fixed rescaled window. Independence gives, for a rescaled bounded interval I, ν_y(I shrunken by δ) P(E) ≤ μ(I) ≤ ν_y(I enlarged by δ)+o(ε). Sandwiching both ways and using δ=o(ε) proves equivalence and equality of the tangent constants.

The operative weight is thus not the global displacement or its mean; it is the local cost of a marked discarded prime. A large movement can be retained in the global coupling while the prime-sieve bound pays for its absence from the finite derivative test.

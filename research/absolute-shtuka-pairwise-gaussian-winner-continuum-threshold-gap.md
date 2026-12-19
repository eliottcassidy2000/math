# Using the winning score itself as the nested threshold

The marked winner probability for m pairwise-independent continuous uniform scores against one marked uniform score (all pairs, including the marked one, independent) satisfies
`sqrt(m) P(win) <= pi/2 - 79/1000` for sqrt(m)>5. The result also holds for the Gaussian pair model by transforming scores to uniforms. This improves [Euler's two-threshold gap](https://github.com/eliottcassidy2000/math/blob/b7d4e3e93172416b77c63d0379b5bb03d8594820/research/absolute-shtuka-pairwise-gaussian-winner-strict-relaxation-gap.md). It bounds the actual winner law, not just a fixed bank of score bins.

## The forced count at every marked score

Let M=sqrt(m), x=M(1-U) be the uniform marked depth, q(x) its winning probability conditional on x, f=q/(1-q), and extend q,f as zero beyond M. Let T_y count rivals at depths less than y, divided by M. Conditional on x, each rival depth is uniform, so E(T_y|x)=y for 0<y<M. This holds for all y simultaneously off one null set by rational thresholds and monotone continuity. In particular E(T_x|x)=x. Since T_x=0 on the winning event, for x<y we have E[T_y 1_{lose}|x]>=x. Splitting the conditional variance of T_y into the two event means gives Var(T_y|x)>=4[x-y(1-q(x))]_+². For x>=y the bound is y² f(x). The unconditional variance from pair independence is y(1-y/M)/M. Hence for y<M,
```
1/y - integral_y^oo f(x) dx
 >= (4/y²) integral_0^y [x-y(1-q(x))]_+² dx .
```
The left side is nonnegative for all y, including y>=M. The sole change from the fixed-threshold proof is keeping x itself as a threshold, rather than stopping at a fixed a below it. It retains the forced allocation throughout the full triangle x<y.

## A separable lower bound on the deficit

Use the exact tangent decomposition in the cited proof, with q_*=1/(1+x²) and w'(y)=4y³/(1+y²)³. Drop the denominator 1-q in the tangent error, and apply the preceding inequality for y<5. This gives
```
pi/2 - integral q >= integral_0^5 (q(x)-q_*(x))² dx
     + integral_(0<x<y<5) 16y/(1+y²)^3 [x-y(1-q(x))]_+² dy dx.
```
Partition [0,5] in steps of 1/40. On an x-cell [a,b], use fully higher y-cells [c,d]. There the positive part is at least [a-d(1-q)]_+, and the integrated y weight is at least 16c/(40(1+d²)^3). If q is no larger than q0=1/(1+b²), replace q_* by q0 in the squared error. If q is larger, the combined bound at that q is at least the discretized penalty at q0: the square is nonnegative and the penalty is increasing. Thus the cell contributes at least 1/40 times the minimum of the same convex expression G(q) on [0,q0], where
```
G(q)=(q-q0)^2 + sum_j w_j [a-d_j(1-q)]_+² .
```
Round every w_j down. At any rational t, G(q)>=G(t)+G'(t)(q-t)+(q-t)^2, so the minimum is at least G(t)-G'(t)^2/4. Selecting t by approximate bisection does not enter the proof.

## Exact replay (Python 3, integer arithmetic)

```python
Q,D,R = 10**4,10**9,10**8
C = 1600*D
W = [D*16*j*1600**2//(1600+(j+1)**2)**3 for j in range(200)]
total = 0
for i in range(200):
    B = 1600+(i+1)**2
    def at(k):
        S = P = 0
        for j in range(i+1,200):
            J = j+1
            z = i*Q-J*(Q-k)
            if z > 0:
                S += W[j]*z*z
                P += W[j]*z*J
        d = k*B-1600*Q
        return d*d*C+S*B*B, d*C+P*B
    lo,hi = 0,Q
    while hi-lo > 1:
        k=(hi+lo)//2
        if at(k)[1] < 0: lo=k
        else: hi=k
    g,v = at(lo)
    # g/(Q*Q*B*B*C)=G(lo/Q), v/(Q*B*C)=G'(lo/Q)/2.
    total += max(0,R*(g*C-v*v)//(Q*B*C)**2)
assert total == 318213592
assert 1000*total > 79*40*R
```

No inference about arithmetic heights or the optimal winner law follows. The gap uses only nested scalar counts; it does not use their off-diagonal joint covariance.
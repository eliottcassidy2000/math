# Keeping the conditional event masses improves the winner gap to 0.158

For m rival scores plus one marked score, suppose that every pair is independent with a common continuous distribution. Then for sqrt(m)>12,
```
sqrt(m) Pr(marked score wins) <= pi/2 - 0.158.
```
[The 0.098 bound](https://github.com/eliottcassidy2000/math/blob/5028f9517194e4a9127001ffa3433e471f9c63e9/research/absolute-shtuka-pairwise-gaussian-winner-gap-098.md) refined the grid for the squared-error version of the nested-threshold inequality. Here the improvement comes from retaining both exact denominators in that inequality. As a control, this version already certifies above 0.132 using cells of width 1/40 and truncation at 5 (with the obvious changes to the replay).

## The two exact penalties

Transform scores to uniforms and write M=sqrt(m), x=M(1-U), q=q(x)=Pr(win|x), q_*=1/(1+x²), and f=q/(1-q). Extend q and f by zero after M. For x<y the normalized larger rival count has mean y and puts at least x of its mean on losses. Its conditional variance is at least
```
[x-y(1-q)]_+²/(q(1-q)).
```
Indeed the covariance with the loss indicator is at least the displayed positive excess whenever it is positive, and the indicator variance is q(1-q). At q=0 or 1 use the nonnegative extended limits. The count with threshold y is zero on wins for x>=y, which gives the separate variance term y² f(x). As in the [continuum-threshold proof](https://github.com/eliottcassidy2000/math/blob/f99c94b518ad982c27313fb24901c40ec20e5bca/research/absolute-shtuka-pairwise-gaussian-winner-continuum-threshold-gap.md), integrate these bounds, then weigh the tail-odds deficit by w'(y)=4y³/(1+y²)³. The exact first-order tangent error in q is (q-q_*)²/(1-q). Dropping positive contributions outside x<12 and y<12, the deficit from pi/2 is at least the integral over x of this exact tangent error plus the integral over the triangle of the exact variance penalty, weighted by 4y/(1+y²)³.

Partition into cells of width 1/P. In x-cell [a,b], write q0=1/(1+b²). In a fully higher y-cell [c,d] replace the positive numerator by [a-d(1-q)]_+² and take weight 4c/(P(1+d²)^3). For q<=q0 the tangent error is at least (q-q0)²/(1-q). For q>=q0 the cell penalty is at least its value at q0, because each ratio [a-d(1-q)]_+²/(q(1-q)) is increasing once positive: it is the sum of the two increasing terms d²(q-h)²/q and d²(q-h)²/(1-q), h=1-a/d>0. Thus it suffices to lower-bound the minimum of
```
G(q) = (q-q0)^2/(1-q) + sum_{higher cells} w [a-d(1-q)]_+²/(q(1-q)).
```
The first term is convex by the quadratic perspective. For each higher cell the two quadratic perspectives are convex on q>h, and their values and first derivatives vanish at h, so extending by zero preserves convexity. At any probe t strictly between zero and one the tangent gives G(q)>=G(t)-|G'(t)|. This last deliberately loose bound costs very little at a good probe and does not assume convergence or correctness of the numerical minimizer.

## Replay

All inequalities below use Python integer floor arithmetic. Floating point only chooses t; any t strictly between zero and one would leave the proof valid. The reported value uses P=200, n=2400. To check the coarse-grid control use P=40 and n=200.
```python
P,Q,R,n = 200,10**8,10**10,2400
total = 0
for i in range(1,n):             # discard the nonnegative first cell
    a, q0 = i/P, 1/(1+((i+1)/P)**2)
    terms = []
    for j in range(i+1,n):
        c,d = j/P,(j+1)/P
        if a <= d*(1-q0): break
        terms.append((d,4*c/P/(1+d*d)**3))
    lo,hi = 0.,q0
    for _ in range(35):
        q=(lo+hi)/2
        V=q*(1-q)
        slope=-(q0-q)*(2-q0-q)/(1-q)**2
        for d,w in terms:
            z=a-d*(1-q)
            if z<=0: break
            slope+=w*(2*d*z/V-z*z*(1-2*q)/V**2)
        if slope<0: lo=q
        else: hi=q
    K=max(1,min(Q-1,round(Q*(lo+hi)/2)))
    C=Q-K
    B=P*P+(i+1)**2
    A=P*P*Q-K*B
    val=R*A*A//(B*B*Q*C)
    der=R*(A*A-2*A*B*C)//(B*B*C*C)
    err=1
    for j in range(i+1,n):
        J=j+1
        Z=i*Q-J*C
        if Z<=0: break
        wn,wd=4*j*P**4,(P*P+J*J)**3
        V=K*C
        val+=R*wn*Z*Z//(wd*P*P*V)
        der+=R*wn*Q*(2*J*Z*V-Z*Z*(Q-2*K))//(wd*P*P*V*V)
        err+=1
    # val/R <= G(K/Q); der/R <= G'(K/Q) <= (der+err)/R.
    total += max(0,val-max(-der,der+err))
assert total*1000 > 158*P*R
```
The equivalent hosted integer calculation returned 316425930371/(200 × 10^10). Neither the optimizing jointly realizable winner constant nor the effect of the full off-diagonal covariance is decided here.

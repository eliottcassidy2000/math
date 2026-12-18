# Sharp nested-menu bounds below Rényi order one, including the Shannon endpoint

The [split inequality for real orders r>1](https://github.com/eliottcassidy2000/abstract-structures/blob/7bc59b54233f5215bacd878932d6a2a5d8e9d50d/abstract-concepts/gilbreath-nested-gap-all-real-powers.md) has a reverse form for **0<r<1**, which gives a sharp upper bound rather than a lower bound on the normalized gap moment. It also yields an exact Shannon entropy penalty for keeping earlier deadlines.

Normalize the log-mass interval to length one. With n gaps of lengths l_i, put S_n(r)=sum l_i^r and H_n=−sum l_i log l_i. Over all nested insertion strategies, for 0<r<1 the largest achievable value of liminf n^(r−1) S_n(r) is
```
K_r = (2^(1−r)−1)/[(1−r)(log 2)^r].
```
Also, the smallest achievable value of limsup(log n−H_n) is
```
−log(log 2) − (log 2)/2 = 0.0199393303… nats.
```
The [same deterministic vanishing-bias schedule](https://github.com/eliottcassidy2000/math/blob/e79a2654be95032098bf0dd31cee1c5529296593/research/hardy-gilbreath-nested-deadline-general-square-divergence.md) attains all these bounds at once, with actual limits over all n.

## Reverse split inequality and the universal bound

Write q=1−p, 0<p<1/2, x=−log q, y=−log p, k=1−r, and h=qx+py. Define A=p^r+q^r−1. Since k exp(kz) is strictly increasing, its average slopes on [0,x] and [0,y] are both strictly below its average on [x,y]. Weight by qx and py. Then
```
A < h·(p^(r−1)−q^(r−1))/log(q/p).
```
With A′=r(p^(r−1)−q^(r−1)) and h′=log(q/p), this says A/h^r increases to its unique maximum at the half split. With c_r=(2^(1−r)−1)/(log 2)^r, any split thus increases S_n by at most c_r(E_n)^r, where E_n=H_(n+1)−H_n.

Concavity of x^r with weights 1/n gives
```
sum_(n≤N) n^(r−1) E_n^r ≤ (sum E_n)^r (sum 1/n)^(1−r) ≤ log N + O(1).
```
Here H_(N+1)≤log(N+1). If A_* is the liminf of n^(r−1) S_n, summation by parts shows that the weighted sum of the increments of S_n is at least (1−r)(A_*−ε) log N−O_ε(1): the coefficient on S_n is (n−1)^(r−1)−n^(r−1), and the terminal term is nonnegative. Compare with c_r log N+O(1) and let ε→0. This proves A_*≤K_r for arbitrary cut order and ratios.

## Entropy and simultaneous attainment

In the length-biased law on gaps, Jensen gives (n^{r−1}S_n(r)≥exp[−(1−r)(log n−H_n)]). Hence the limsup Shannon deficit is at least −log K_r/(1−r); letting r rise to one gives the stated bound. The limiting constant is small but positive, unlike a fresh equal-spacing design at each budget.

For the attaining schedule, the overshoot U of the sampled gap converges to uniform on [0,log 2]. At threshold partitions the number of gaps is exp(t)·E exp(U_t), while H_n=t+E U_t. Thus the Shannon deficit tends to log E exp(U)−E U=−log(log 2)−(log 2)/2. The normalized power tends to (E exp U)^(r−1)E exp[(1−r)U]=K_r. In a partial tie batch the affected sampled mass is o(1); the additional entropy is at most log 2 times that mass, and the changes in gap count and normalized powers also tend to zero. So the limits are not restricted to completed threshold levels.

These are information and gap-functionals of a nested synthetic deadline menu. They do not bound real prime-gap entropy.

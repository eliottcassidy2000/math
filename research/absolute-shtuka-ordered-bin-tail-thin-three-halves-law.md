# The exact feedback value has a three-halves correction at the thin endpoint

The [ordered-bin limiting feedback value](./absolute-shtuka-ordered-bin-tail-exact-feedback-limit.md) satisfies
```
F(a) = min_(0≤p≤1) [p²/a+(1−p)³F(p)],      F(0)=1/3.
```
Its known linear expansion sharpens to
```
F(a)=1/3−a+(8/3) a^(3/2)+o(a^(3/2)).
```
This is the feedback value for the ordered-bin model, not the unrestricted Gaussian winner constant.

Let B_c(a)=1/3−a+c a^(3/2), with c>0 fixed. Write TB_c for the expression on the right with B_c in place of F, minimizing over 0≤p≤a. For a small enough the minimizer is interior and unique: the second derivative is 2/a+O(1)+positive O(p^(−1/2)), so it is positive, and the first derivative is negative at 0 and positive at a. Expand
```
(1−p)³B_c(p)=1/3−2p+c p^(3/2)+4p²+O(p^(5/2)).
```
The derivative equation gives p=a−(3c/4)a^(3/2)+O(a²). Substituting in the value (or completing the square near p=a) yields
```
TB_c(a)−B_c(a) = [4−9c²/16]a²+O(a^(5/2)).
```
In particular the coefficient that cancels this defect is **8/3**, not 2. With c<8/3 the barrier is eventually a strict subsolution; c>8/3 gives a supersolution.

For the lower barrier follow an optimal F policy, which the cited proof shows stays below the current a and tends to zero. The subsolution is no larger than the stage cost plus its discounted value at each chosen next state. Sum and compare with the exact F recursion. At the shrinking endpoint B_c−F tends to zero, and the product of discounts is at most one. Thus B_c≤F on a sufficiently small interval. For the upper barrier follow the explicit local B_c minimizing policy, whose a−p=(3c/4)a^(3/2)+O(a²) is positive. Its states also tend to zero. The supersolution bounds the sum of those stages plus its discounted endpoint from above; F is no larger than the same sum plus the discounted F endpoint. The endpoint difference tends to zero again, giving F≤B_c. Squeeze c to 8/3 from each side. This establishes the sharp correction and uses no assumptions about a numerical optimizer.

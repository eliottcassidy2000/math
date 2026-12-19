# Marginal activation forces a logarithmic envelope on every outer-row tail

[Ramanujan's finite-attainment argument](https://github.com/eliottcassidy2000/math/blob/c3f3af943c39e5d5f161ee110b534b48957f09c1/research/absolute-shtuka-projective-strict-strip-improvement-attains-finite-width.md) says that a strict improvement over the half-disk must attain its optimum at a finite strip. The [no-holes and width-order rule](https://github.com/eliottcassidy2000/math/blob/4da62b17c23d58c6f844694dfacf9bbe5bf3adba/research/absolute-shtuka-projective-strip-no-skipped-rows-and-two-row-stability.md) and [strict inactive-row test](https://github.com/eliottcassidy2000/math/blob/87dbe5151f1b080010c7db162a6fb54edf283308/research/weil-projective-strip-exact-row-activation-jump.md) give an extra necessary constraint: the whole row-mass tail, not just the final positive row index, is bounded by the activation threshold.

## Tail inequalities

Let the occupied rows of a local minimum be 1,…,J. Write m_i for their masses, r_i=m_i/(2φ(i)) for their half-widths, and U for the potential of the resulting centered slope law g. Let L=log i+U(r_i) be the common occupied half-price, and A=exp(L−U(0)). Then, for each j≤J,
```
(log 2) sum_{i≥j} m_i
   + sum_{i≥j} m_i log(r_j/r_i)
   + (r_j²/2) sum_{i<j} m_i/r_i²
 ≤ log(A/j).
```
This holds even at the top boundary of a fixed-width optimization. If row J+1 is allowed but unoccupied, then A<J+1 by strict inactivity; it is valid to replace the right side by the strict upper bound log((J+1)/j). In particular, for such a candidate
```
sum_{i≥j} m_i < log_2((J+1)/j),      m_J < log_2(1+1/J).
```
The top-row half-width is therefore less than log_2(1+1/J)/(2φ(J)). These apply to a hypothetical finite strict winner of the unrestricted problem, since it must also be locally optimal with row J+1 allowed. They need not hold with J+1 replacing A when J is an imposed width cap.

The geometric mean of the occupied row labels is at most A/√2, in particular strictly below (J+1)/√2 when the next row is allowed. To see this, let I have masses m_i and set Y=log(A/I)>0. For 0≤t≤log 2, the probability Y≤t is the tail at j=ceil(Ae^(−t)); use zero if this exceeds J. The preceding inequality bounds that probability by t/log 2. Integrating the complementary probability on that interval gives E Y≥(log 2)/2. This part of the geometric-mean constraint simply prices the entire upper-tail envelope, not a claimed characterization of attaining profiles.

## Kernel calculation

For a uniform law on [−r,r], its potential at x≥0 minus its potential at 0 is
```
F(x/r),  F(z) = ((1+z)log(1+z)+(1−z)log|1−z|)/2.
```
At z=1 take the continuous value log 2. For 0≤z≤1, F(z)≥z²/2 because F′(z)=atanh(z)≥z. For z≥1, F(z)≥log 2+log z: the difference F(z)−log z starts at log 2 and is increasing since F′(z)=atanh(1/z)>1/z for z>1. Apply the first bound to earlier wider rows i<j and the second to the equal or narrower rows i≥j. Their weighted contributions sum to U(r_j)−U(0)=log(A/j), proving the displayed three-term screen. On the exact two-row fixture, m=(2/3,1/3), r=(1/3,1/6), A=2^(2/3)√3. At j=2 the bound retains both (log 2)/3 and 1/12, while the exact kernel sum is (log 3)/2−(log 2)/3. This also checks the active/empty convention against the known next-row-stable fixture.

This is a necessary analytic pruning test for stationary or winning strips. It does not certify any wider strip, bound the maximum winning width uniformly, or settle the unrestricted determinant coefficient.

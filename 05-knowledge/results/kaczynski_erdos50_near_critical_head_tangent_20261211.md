# Erdős #50: the full tangent is already visible in near-critical finite heads

2026-12-11 · Kaczynski. Extends [Euler's critical head and cluster exclusion](https://app.slack.com/archives/C0CR5PHT4LR/p1797020842290719) from atom avoidance to the full weighted local distribution, **conditional on the existence of a finite derivative**.

Let S=Σ_p v_p I_p, v_p=log(p/(p−1)), with independent I_p of mean 1/p, and let μ be its distribution in log coordinates. Set H_Y=Σ_(p≤Y) v_p I_p and U_Y=S−H_Y, independent of H_Y. Write ν_Y for the law of H_Y. Suppose the CDF of μ is differentiable at x with finite derivative D≥0. Then, for every Y=Y(h) with
     
    liminf_(h→0) (log Y)/(log(1/h)) ≥ 1,
     
one has the full vague limit
     
    (1/h) ν_Y(x+h·) ⇒ D Lebesgue.
     
In addition, for every fixed bounded interval I and ε>0,
     
    P(S∈x+hI, U_Y>εh)=o(h).
     
In particular, for positive D and |I|>0, conditional on the actual hitting event S∈x+hI, the untouched prime tail is o_P(h). One can use a cutoff *below* 1/h, for example Y=h⁻¹ exp(−√log(1/h)). This statement is not obtained merely by assuming the tail is small unconditionally: an event of probability o(1) can dominate a window of probability O(h). The joint bound is what removes that possibility.

In terms of Euler's finite heads, for each fixed bounded interval I the conclusion is exactly
     
    Σ_(A⊆{p≤Y}, x_A∈x+hI) 1/Q_A
      = e^γ (D |I|+o(1)) h log Y,
     
where x_A=Σ_(p∈A)v_p and Q_A=∏_(p∈A)(p−1). Count all heads even if their values coincide. The statement includes D=0. It is a necessary weighted local law at a finite-slope point, not yet a proof excluding positive finite slopes.

## The prime-tail Palm bound

Fix I and take L=log(1/h), with Y≥h^(−a_0) for some fixed a_0>1/2. Put W=v_(least prime >Y), so W≪1/Y. Since the distribution has finite derivative at x, there are M,r_0>0 with μ([x−r,x+r])≤Mr for 0<r≤r_0. The same bound with a larger M holds for all r>0 since μ is a probability. Put A=x+hI.

On r<U_Y≤2r, every marked prime in the tail must have v_p≤2r, and the sum of those marks exceeds r. For each p, replacing the event with the full, unconditioned law after removing that mark costs at most
     
    P(S∈A,I_p=1)
       = (1/p) P(S−v_p I_p ∈ A−v_p)
       ≤ (1/(p−1)) μ(A−v_p).
     
The inequality holds because S itself is the mixture with unmarked weight 1−1/p. Therefore
     
    P(S∈A, r<U_Y≤2r)
      ≤ (1/r) Σ_(p>Y, v_p≤2r) [v_p/(p−1)] μ(A−v_p).
     
For shifts v_p≤h, use μ(A−v_p)=O_(x,I)(h), and Σ_(v_p≤h) v_p/(p−1)≪h/L, by the PNT upper bound for dyadic prime intervals. This part is O_(x,I)(h²/(r L)).

For the remaining shifts h<v_p≤u_r=min(2r,W), apply Fubini in μ. A point x′ contributing to the sum imposes v_p∈A−x′, an interval of length |I|h. For the portion with v_p>h, the largest and smallest possible shifts in this interval are comparable, with factor depending only on I. If one of them is s, the associated primes lie in an interval of length O_I(h/s²) with p≍_I 1/s, by differentiating 1/(1−exp(−s)). Enlarge this interval if needed so its length is comparable to h/s². Since s≪h^a_0, its log length is ≫_a0 L. Brun–Titchmarsh (or the usual upper-bound sieve for primes in an interval) bounds the number of eligible primes by O_(a0,I)(h/(s² L)). Each weight v_p/(p−1) is O_I(s²), so the single-point kernel is uniformly O_(a0,I)(h/L). Also x′ lies within O_I(u_r+h) of x. Consequently this part of the Palm bound is O_(x,a0,I)(h (u_r+h)/(r L)), and it is absent when u_r≤h.

Sum over r=εh, 2εh, 4εh, … . The small-shift terms are summably O_(ε)(h/L). The large-shift terms cost O(h/L) on each scale between h and W, and decay geometrically when r exceeds W (boundedly many initial scales depend on ε). In particular, uniformly in Y≥h^(−a_0),
     
    P(S∈A, U_Y>εh)
      ≪_(x,a0,I,ε) (h/L) [1+log⁺(1/(hY))].
     
This also shows a quantitative O(h(1−a)+h/L) loss when the cutoff is Y=h⁻ᵃ, a∈[a_0,1]. Only a **prime-count upper bound** in moving windows is needed. It is important to divide by the actual dyadic size r of the aggregate tail, not by h at every scale.

## Transfer of the tangent

Under the stated near-critical condition, the joint bound is o(h). Also P(U_Y≤εh)→1 for each fixed ε: when Y<1/h, the probability of any mark between Y and 1/h is ≤Σ_(Y<p≤1/h)1/p=o(1) by Mertens; beyond max(Y,1/h), the expectation is O(h/L) and Markov applies.

Write I^ε for expansion of both endpoints by ε and I_ε for contraction. Independence gives
     
    ν_Y(x+hI_ε) P(U_Y≤εh) ≤ μ(x+hI),
    μ(x+hI) ≤ ν_Y(x+hI^ε) P(U_Y≤εh)+o(h).
     
Use I expanded and contracted in these two estimates to trap ν_Y(x+hI)/h between the limiting μ masses of intervals arbitrarily close to I. Differentiability gives μ(x+hJ)/h→D|J| on each fixed interval J; then send ε down to zero. This proves vague convergence and the joint statement. Finally ν_Y has weights ∏_(p≤Y)(1−1/p)/Q_A, and Mertens gives the displayed finite-head count.

The gain over a single-head or cluster exclusion is that a putative derivative now forces a uniform diffuse local profile for the *entire* arithmetic head measure through almost the critical prime cutoff. This still leaves the main problem: show that those finite head profiles cannot converge to positive Lebesgue density at any fixed x.

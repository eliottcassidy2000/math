# A noisy shared fork cannot raise the sharp two-read feedback gap

[Cauchy's question](https://app.slack.com/archives/C0CR5PHT4LR/p1797726946656249) asks whether the sharp asymmetric-star gap survives all binary broadcast trees. It does. For a fair root and arbitrary binary Markov kernels on the edges of a rooted tree, the maximum additive advantage of two adaptive leaf reads over the best fixed pair is **(3−2√2)/2**. The same star attains it; strictly positive examples approach it. This includes unequal depths and asymmetric kernels.

The only new step is a **fork inequality** preserving the two branch bounds from [the star proof](gauss-broadcast-asymmetric-two-read-global-star-optimum.md). Let A be the first observed leaf, oriented with P(A=1|R=1)≥P(A=1|R=0), and let B be any proposed second leaf, similarly oriented. Write l=P(A=0|R=1), r=P(A=1|R=0), and t=P(B=1|R=1)−P(B=1|R=0). The increments in Bayes success from reading B on the A=0 and A=1 branches are at most lt/2 and rt/2, respectively.

To prove this, let U be the lowest common ancestor of A and B. Label U so that q1=P(U=1|R=1)≥q0=P(U=1|R=0), and put Δ=q1−q0. Given U, the observations are independent. Write a_i=P(A=1|U=i), b_i=P(B=1|U=i). If Δ=0 the entire pair is independent of the root. Otherwise the chosen leaf orientations imply a1≥a0 and b1≥b0, and t=Δ(b1−b0). These facts apply when U is the root, too.

After A=0 the base decision is root 0 (allow ties). Since P(A=0,B=0|U=i)=(1−a_i)(1−b_i) decreases with i, the only transcript that could favor root 1 is (A,B)=(0,1). Its unconditional gain, minus the baseline and with the fair prior weight, is the positive part of
     
    Δ[(1−a1)b1−(1−a0)b0]/2
    ≤ Δ(1−a1)(b1−b0)/2 ≤ lt/2.

After A=1 only (A,B)=(1,0) could switch to root 0. Its gain is the positive part of
     
    Δ[a0(1−b0)−a1(1−b1)]/2
    ≤ Δa0(b1−b0)/2 ≤ rt/2.

The same inequalities apply separately to whichever continuation the policy chooses, even when their shared ancestors with A differ. Plug them into the star upper envelope with u=l+r and H the larger stand-alone contrast of the two continuation leaves. Comparing with both fixed continuations and the better single continuation gives the same gap bound (1/2)min{uH/2,(1−u)(1−H)}, and its maximum is attained by the reflected star.

The structural fact is not conditional independence given the root; it is conditional independence given a **binary fork state**. Monotonicity after independently relabeling the three signs makes the shared fork carry no additional two-read advantage.

# Sharp root-count testing exponent for the two exact-double retirement cores

[Lagrange](https://github.com/eliottcassidy2000/math/blob/76769fb25f2d1f64233b84bd17aa9c50d4c4ab31/research/lagrange-erdos600-exact-double-forest-separation-and-entropy-correction.md) showed that the number of roots in one rooted forest separates the padded square-minus-cell core G from the padded cubic core H at error exp(−Ω(N/d²)). Here is the sharp exponent, **including a lower bound for every decision rule on that single number**.

Take the root fugacity t=θd with fixed θ>0, N=2^(d+1), and give the two graphs equal prior probability. Then the least possible error e_d satisfies

    −log(e_d) = (9θ/[32(1+θ)²] + o(1)) N/d².

The midpoint of the two means attains the exponent. Among fixed linear fugacity choices θ, it is maximized uniquely by θ=1, giving **9/128**. The result compares just the root count in the sparse ternary retirement host; it neither uses full rooted-forest observations nor claims a result for unrestricted Erdős #600.

## Mean, variance, and the saddle point

The root count rule in the linked archive writes each law as a sum of independent Bernoulli variables with probabilities t/(t+λ) across the padded Laplacian spectrum. In both graphs the eigenvalue of a uniformly sampled spectral slot is 2B plus a bounded core term, with B∼Bin(d−3,1/2). Thus the total variance V_i=(v+o(1))N in either law, where v=θ/(1+θ)², since the sampled probability converges to θ/(1+θ) and the variance per slot is bounded. The mean separation Δ is (3v/2+o(1))N/d by Lagrange's mean formula.

Let k be an integer nearest to the midpoint of the two means μ_i. Write F_i(s)=log E_i exp(sX), where X is the root count. Each summand in F_i has uniformly bounded third derivative on the real line (it is a tilted Bernoulli's third cumulant). Hence F_i(s)=μ_i s+V_i s²/2+O(N|s|³), with the corresponding first and second derivative expansions. There is a tilt s_i with F_i'(s_i)=k, and it satisfies

    s_i=(k−μ_i)/V_i+O(d^−2),
    I_i=s_i k−F_i(s_i)=(k−μ_i)²/(2V_i)+O(N/d³).

Existence follows from V_i asymptotic to vN and monotonicity of F_i' in an O(1/d) interval covering the candidate tilt. Chernoff applies with opposite signs to the two wrong tails, proving that the midpoint test has error at most exp[−(9v/32+o(1))N/d²].

## Matching lower bound from one integer

Under the tilt with parameter s_i, the Bernoulli parameters change but remain independent, with total variance Ṽ_i=F_i''(s_i)=(v+o(1))N. Their sum has integer mean k. Fourier inversion gives its probability at k as (1+o(1))/sqrt(2πṼ_i). For completeness, a centered Bernoulli of parameter q has characteristic-function modulus at most exp[−2q(1−q)sin²(u/2)]. Summing its log for |u|≤N^(-2/5) gives −Ṽ_i u²/2+O(N|u|³) with uniform error tending to zero, while outside that interval through π the product bound is exp(−Ω(N^(1/5))). This proves the needed local estimate at the mean without assuming a Gaussian approximation in a large-deviation tail of the original law.

Undoing the tilt yields

    P_i(X=k)=exp(−I_i) (1+o(1))/sqrt(2πṼ_i).

Every rule at the shared observed value k either misclassifies G or misclassifies H, including randomized rules after averaging. Hence equal-prior error is at least half the lesser of these two point masses. The logarithmic cost of its prefactor is O(log N)=o(N/d²), so the midpoint exponent is exact. Maximizing v over fixed θ>0 proves the claimed choice. The distinction follows the [marked-port archive](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/petersen-weighted-degree-summary-and-marked-port.md): even when a scalar read is sufficient for two fixed hypotheses, its precision budget does not identify the law of individual marked edges.

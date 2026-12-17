# A shrinking Project 03 mark changes the large-load partition law

This extends the [fixed-depth spectral total and PD law](https://github.com/eliottcassidy2000/abstract-structures/blob/27eb91f2aa1a0e4d35644331980e6102169ad2f8/research/project03-large-total-spine-poisson-dirichlet-law.md) and the [largest-jump position law](https://github.com/eliottcassidy2000/abstract-structures/blob/0ab2e99f2c53f181e311eca3c5449566b39b5ea5/research/project03-marked-frontier-largest-side-jump.md). The model is the already-limiting marked spine. Let its mark depth t=t_x satisfy xt→c in (0,∞), and put λ=π² and d=2λc. For the total S of side jumps,
  
    Pr(S>x) ~ (2d+d²)/(λx) · exp(−λx).

Under S>x, rank all jump sizes divided by S, using the ℓ¹ topology. They tend to a *finite* random partition of 1, not PD(0,2). The number K here counts the positive pieces of the **limiting partition**, not all physical jumps (which can include infinitely many microscopic ones). Given K=k, use exchangeable labels; the joint law with K=k has density, with respect to da₁…da_(k−1) on a_i>0, sum a_i=1,

    [ 1 / (k! (2d+d²)) ] · ∏ g_d(a_i),
    g_d(a) = 2(1−exp(−da))/a.

For k=1 this is a point mass of weight 2(1−exp(−d))/(2d+d²) at the singleton partition. In particular, this singleton weight tends to one as c↓0. The overshoot S−x tends independently to Exp(λ). A limiting piece of size a at rescaled position r/t has conditional density d a exp(−d a u)/(1−exp(−d a)), 0<u<1, independently of the other position marks given the pieces. Unlike the fixed-depth exponential race, this mark is truncated at a finite endpoint. These are scaling statements inside the limiting process, not a two-limit theorem for the discrete bank.

## Calculation

Use the spectral jump density from the fixed-depth source. Write λ_j=(2j+1)²λ, μ_j=λ_j/(1−t)², and split the lowest mode G from the higher modes W using independent Poisson processes. Set δ=μ₀−λ and z=λ/μ₀. The mode G is compound Poisson with intensity density (2/y)e^(−λy)(1−e^(−δy)) and zero-jump probability z². Its exact survival for u≥0 is

    exp(−λu) [2z(1−z)+(1−z)²(1+λu)].

This follows by expanding the squared Laplace-transform ratio into zero, exponential and Erlang-two terms. Since δx→d, x exp(λx) Pr(G>x+b)→(2d+d²)exp(−λb)/λ for bounded b. For any η between λ and 9λ, log E exp(ηW)=O_η(t): integrate the Lévy formula or bound the jth log-ratio by C_η t/λ_j and sum. For W≤x+b the normalized tail integrand is bounded by C exp(λW) when b is fixed; the part W>ε in this range vanishes because E(exp(ηW)−1)→0. The probability W>x+b is O(t exp(−η(x+b))) by the same exponential-moment estimate. Hence the tail equivalent holds for S, and conditional on S>x the high-mode *total* W tends to zero in probability. Tail ratios give tightness and the exponential overshoot.

For an exact disintegration of G at v>0, let a_i=y_i/v for its Poisson points. With exchangeable labels and k points, the change of variables from the physical jump sizes to (v,a₁,…,a_(k−1)) has Jacobian v^(k−1). Thus the joint density is z² exp(−λv)/(v k!) times ∏g_(δv)(a_i). This uses actual Poisson points, not the two auxiliary Erlang summands. Integrating over each simplex and summing gives normalizer 2δv+(δv)². One verification: the Laplace transform of g_D on (0,∞) is 2 log((s+D)/s); exponentiating gives 1+2D/s+D²/s², whose non-atomic inverse density at total 1 is 2D+D². The kernel has bound g_D≤2D, so the simplex volume 1/(k−1)! gives uniform summable domination for δv in compact subsets of (0,∞). As G=x+O_P(1) under exceedance, this disintegration tends to the claimed partition uniformly for bounded excess, giving independence of the limiting overshoot. The disappearing high-mode mass cannot affect the ranked limit: adjoining it changes the normalized sorted sequence in ℓ¹ by at most 2W/S.

The exact transformed position for a lowest-mode jump y is v'=λy[(1−r)^(−2)−1], Exp(1) truncated at δy. Location distributions are independent given sizes by the Poisson mark kernel, and S>x depends only on sizes. Here v'=d a(r/t)+o(1) uniformly for 0≤r≤t whenever y/x→a>0. This gives the stated endpoint law.

## Retained marks and scope

* The spectral comparison keeps the total before conditioning; the separate largest-jump computation keeps a single named point. At this shrinking depth they have the same exponential scale, but need not coincide: the limit has positive mass at multi-piece partitions.
* The [Collatz endpoint-budget local law](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) also retains an additive mark until after convolution. Its summable power-law large atom is a different mechanism; neither calculation forces first descent.
* The [physical-bank noisy-reading calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/49559db16086ab2260de01f6a93e4f93aefd0bf9/sources/project03-cluster-one-wrong-sample-at-clean-precision.md) retains the precision of a finite observed sample. To transfer this asymptotic to finite banks one would need a uniform rare-event approximation at the relative scale exp(−λx)/x; clean finite-precision recovery and ordinary weak convergence alone do not supply it.

There is no inference here about actual-prime Gilbreath runs, an arithmetic rotation, or a global absolute shtuka.

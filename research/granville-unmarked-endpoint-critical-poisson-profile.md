# The unmarked critical endpoint profile is Gaussian Poisson shot noise

**Granville random set only.** This closes the fixed-ratio window in [Kaczynski's unmarked cutoff](https://github.com/eliottcassidy2000/math/commit/984a1c9a2717b264c0d12c6106c87051b0cc8965), distinct from the earlier [marked-column wrapped Gaussian](https://github.com/eliottcassidy2000/math/commit/d5a99ee3dd7b5cd6f10386f6d958db8baf250c6d). Use the dyadic sieve of [Perez Ibarra–Flores Rodriguez](https://arxiv.org/html/2612.17568v1). Let x be the physical point of expected success rank n, V the count variance there, Σ=sqrt(V) log x, and P=φ(Q)/Q the local density of candidates (wheel Q includes 2). If the dyadic physical modulus D satisfies κ_n=2PΣ/D→κ in (0,∞), then the total variation of g_n modulo D from uniform odd residues converges to
```
1 − E min(1, κ^(-1) Σ_{t∈Π_κ} φ(t))
  = (1/2) E |κ^(-1) Σ_{t∈Π_κ} φ(t) − 1|.
```
Here Π_κ is a homogeneous Poisson process of intensity κ on the real line and φ is the standard normal density. This profile is strictly between zero and one for finite positive κ, tending to zero as κ grows and to one as κ vanishes.

**Rank local limit.** Uniformly at survivor sites v within TΣ of x for fixed T, the order-statistic mass is [φ((v−x)/Σ)+o_T(1)]/(PΣ). It is q(v) times a Poisson-binomial atom for the number of earlier retained sites. The mean there differs from n by (v−x)/log x + o(sqrt V), by summing survivors across full wheel periods and bounding endpoint fragments by Q=x^o(1); the variance is V(1+o(1)). The uniform lattice Gaussian estimate follows by Fourier inversion: the characteristic modulus is bounded by exp(−2V sin²(t/2)), while the rescaled central Taylor expansion tends to the Gaussian. The mass outside TΣ tends to zero with T, by the count CLT at the two endpoints. If this window crosses a dyadic boundary, the two wheels are nested, their cutoffs have ratio tending to one, and Mertens gives P_1/P_2→1. Using the smaller wheel throughout costs o(1) in TV: the extra eligible positions are O(Σ|P_1−P_2|+Q_1+Q_2), each of mass O(1/(PΣ)); the inverse-density normalization changes by o(1) relatively. Thus either local density gives the same limit. The uniform LLT residual sums to o(1), since there are O(PΣ) relevant eligible sites.

**Random translate from forgetting the wheel mark.** Represent odd residue classes by r in one interval of D integers centered at x; R=D/2 is their count. The sites in a fiber are r+Dk, k∈Z. Eligibility is gcd(A+k,Q/2)=1, with A=r D^(-1) modulo the odd wheel. A uniform odd r gives A uniform mod Q/2 up to o(1) in TV, because D≫Q. The standardized offset (r−x)/Σ is o(1), while D/Σ=(2P)/κ_n. By the reduced-residue correlation theorem of [Granville–Kurlberg, Theorems 1 and 12](https://kurlberg.github.io/eprints/crt.pdf), a uniformly translated reduced-residue process, with coordinates multiplied by its density 2P, converges locally to a stationary Poisson process of intensity one. For clarity, mixed factorial moments of bounded-interval counts follow by marking one member of each tuple and applying the k-level spacing correlations to the differences. Partition the marked location on a fixed mesh; its lower/upper endpoint spacing boxes have limiting volumes by the same correlation theorem. Shrinking the mesh gives exactly the product Poisson factorial moments. Those determine the limiting finite-dimensional counts. Dividing coordinates by κ_n gives intensity κ. The shift by (r−x)/Σ does not affect compact Gaussian test integrals.

**Read the unmarked law.** If w_r denotes the probability of residue r, then on a fixed central window the LLT gives Rw_r by summing φ over the standardized fiber and dividing by κ_n, up to o(1) in average absolute error. This converges in distribution under uniform r to the truncated Poisson sum divided by κ. The omitted average mass is precisely the order-statistic tail; Campbell's mean bounds the corresponding Poisson tail. Thus let T grow and apply the bounded continuous test min(1,z) to Rw_r. Total variation is exactly 1−E_r min(1,Rw_r). The limit has mean one and variance κ^(-1)∫φ²>0, giving positive TV and the zero large-κ limit; it is positive almost surely, so TV<1. For small κ, the probability of any point in a fixed central window tends to zero, and the expected contribution outside it is just the Gaussian tail, proving the one limit.

The random translation here arises by averaging over residue labels. It does not assume any fresh randomness in the deterministic wheel. Independent retention is essential for the rank local limit; no true-prime counterpart is implied.

## Shape and endpoint constants of the transition

Write F(κ) for the limiting TV and S_κ for the normalized Poisson integral. Poisson thinning from a larger rate to a smaller one gives E[S_small | larger process]=S_large, so F decreases by convexity. It is strictly decreasing: on a positive-probability larger-rate configuration with enough mass in a finite window to exceed the smaller-rate threshold, retaining all of those points puts S_small above 1, while omitting sufficiently many central points puts it below 1 with positive conditional probability. The unthinned total tail mass tends to zero as the window increases, so both conditional events exist; strictness follows in the Jensen inequality for the absolute deviation.

As κ→∞, the centered Poisson integral divided by sqrt(κ) obeys the Gaussian CLT (expand its exponential formula). Uniform integrability of the normalized absolute deviation follows from the exact second moment. With ∫φ²=1/(2sqrt π), this yields
```
F(κ) ~ 1/(2 π^(3/4) sqrt κ).
```
As κ→0, let a>0 solve φ(a)=κ. If there is a point in [−a,a], then S_κ≥1. This event has probability 1−exp(−2κa). Outside that event the entire contribution to E min(1,S_κ) is at most ∫_|t|>a φ(t) dt ~2κ/a. The two bounds give
```
1−F(κ) ~ 2κ sqrt(2 log(1/κ)).
```
In this model x~n log n, V~n, and Mertens gives P~e^(−γ_E)/log log n, so for D~τ sqrt(n) log n/log log n the rate is κ=2e^(−γ_E)/τ. The change-of-wheel argument above is why there is no boundary parameter in this unmarked profile, even though one survives in separately marked laws.

## Exact slope without differencing the profile

Let Y_κ=Σ_{t∈Π_κ} φ(t), unnormalized, and write F(κ)=κ^-1 E[(κ−Y_κ)_+]. The exact derivative is
```
κ F'(κ) = −∫ E[(κ−Y_κ) 1_{0<κ−Y_κ≤φ(t)}] dt .
```
For the Gaussian the right side is −2 E[B sqrt(2 log(φ(0)/B)) 1_{0<B≤φ(0)}], with B=κ−Y_κ. Thus the derivative only reads the mass within one jump of the threshold. To derive it, couple Poisson processes by their increasing intensity. For the numerator G, differentiating the threshold and applying the finite-first-moment compound Poisson generator gives
```
G'(κ) = P(Y_κ<κ) − ∫ E min(φ(t),(κ−Y_κ)_+) dt.
```
The generator step follows first with |t| bounded, and truncating omitted jumps costs at most h∫_|t|>T φ(t) in an intensity increment h, since the positive-part function is 1-Lipschitz. The threshold differentiation holds since Y_κ has no atoms: conditional on at least one point in a bounded interval, one point is continuous and φ is nonconstant with finite preimages there, and the probability of an empty interval tends to zero as it grows. The Poisson insertion identity (Mecke or direct conditional counting on finite intervals) gives E[Y_κ 1_{Y_κ<κ}]=κ∫φ(t)P(Y_κ+φ(t)<κ)dt. Substitute in κF'=G'−F to obtain the displayed formula. It is strictly negative: any open subinterval of (0,∞) has positive Y_κ probability by placing finitely many chosen small jumps in a bounded window, excluding the other points there, and requiring a small remaining tail (positive probability by its vanishing mean). In particular the window immediately below κ that is less than one Gaussian jump wide has positive mass. This gives a local monotonicity certificate stronger than comparing the two endpoint asymptotics.

# First descent with a fixed dyadic phase: exact density and an exceptional subtree

**Status.** Uniform phase-conditioned stopping bounds and an exact 2-adic dimension in the all-odd-valuation lane. No proof of universal Collatz descent. This extends the valuation split of [valuation-tree clocks](session94_recursive_ports_crt_clocks_20261029/dynamics/VALUATION_TREE_CLOCKS.md), the [Jacobsthal dyadic phase](dyadic_phase_ternary_euler_asymptotics_20261209.md), and the distinct, unconditioned [ballot/Spitzer count](collatz_nodescent_order_20260926_spitzer_ballot.md).

Work on odd seeds n>1 with S(n)=(3n+1)/2^a, a=v_2(3n+1). Let τ(n) be the least j≥1 with S^j(n)<n. If τ(n) is finite for every such seed, strong induction proves Collatz (even starts first divide by two). The relevant target is first descent below the *original* seed, not a single step that happens to be decreasing.

## The valuation phase is exactly the next residue modulo three

The preceding Euler/Zeckendorf test at u=3n selects even a; since a≥1, this means a≥2, so it certifies S(n)<n. It isn't necessary: odd a≥3 also gives a drop. Exactly a=1 increases at an odd input. When a=1, S(n)+1=(3/2)(n+1), so the initial increasing run of such steps has length v_2(n+1)−1. Its ending step may still leave the orbit well above the original seed.

Set b_i=1 for an even a_i and b_i=0 for an odd a_i, and write a_i=1+b_i+2J_i with J_i≥0. Since 3n_i+1≡1 mod 3, the next odd iterate is 1 mod 3 if b_i=1 and 2 mod 3 if b_i=0. Thus conditioning on the entire finite phase word is conditioning on the next-state ternary residue itinerary, not on a fictitious independent choice of future states.

A prescribed valuation word a_1,...,a_k gives one odd residue class modulo 2^(A_k+1), A_k=sum_i a_i. Inductively, on the old cylinder S^k is affine with slope 3^k/2^A_k; increasing a representative by one cylinder modulus shifts the next odd input by 2·3^k, a unit in the odd-input coordinate. Appending the next valuation cuts exactly the indicated congruence. In relative Haar measure on the odd integers (and ordinary relative density for a fixed word), the word weight is 2^(-A_k). Hence, given *any* phase word, the J_i are independent with law P(J=j)=(3/4)4^(-j). The two conditional means of a_i are 5/3 and 8/3. Even the least favorable all-odd phase has mean 5/3>log_2 3.

## A stopping estimate uniform in the entire phase word

Put α=log_2 3, δ=(α−1)/2, B_j=sum_(i≤j)b_i. For fixed k and a fixed phase word, the density of exact non-descent through k odd steps relative to that phase class is precisely

    P( sum_(i≤j) J_i ≤ δ j−B_j/2 for every 1≤j≤k ).

To pass from real orbit stopping to this coefficient test in density, each fixed valuation word has slopes 3^j/2^A_j and nonnegative intercepts. A slope greater than 1 at every prefix guarantees non-descent on its whole positive cylinder. If a prefix slope is less than 1, only finitely many of its positive representatives can survive. For completeness there are only finitely many words to check for survivors at each fixed k outside a bounded set: if all n_i≥n then

    (S^j(n)/n) ≤ 3^j/2^A_j · (1+1/(3n))^j,

so A_k≤k[α+log_2(1+1/(3n))]. This bounds A_k and hence all k valuations uniformly as n grows. Equality of nonempty prefix slope with 1 is impossible.

For q=4δ/(1+δ)<1, the terminal inequality and the geometric generating function give the uniform bound

    density ≤ [ (3/(4−q)) q^(−δ) ]^k q^(B_k/2)
            = (0.9980219107...)^k q^(B_k/2).

Indeed E(q^J)=3/(4−q), and q^j decreases in j. This proves exponential decay even under a prescribed adversarial modulo-three itinerary, in the finite-word relative-density sense. With a fixed number of even valuations, pushing them earlier can only reduce coefficient-survivor density, by the same prefix test and coupling the J_i. The estimate does not give random valuations on a *single* orbit, and it does not take X→∞ uniformly through arbitrary k on the scale of one seed.

## Exact size of the residual all-odd 2-adic obstruction

Let K be the subset of the odd 2-adics with all a_i odd and no *coefficient* descent, i.e. A_j≤αj at every prefix. It consists of well-defined finite valuations, not of singular inputs where 3n_i+1=0. Write

    h_geom(t)=(1+t)log_2(1+t)−t log_2 t.

Then in the 2-adic metric,

    dim_H K = h_geom(δ)/(1+2δ) = 0.6291274359...

as compared with log_2 φ=0.6942419136... for the full all-odd-valuation lane before imposing stopping. The latter follows by viewing a single letter j as a branch of scale 2^(-(1+2j)); the disjoint cylinder scales solve z/(1−z²)=1 with z=2^(−dimension), or by the same composition counts as below with the optimum unconstrained mean.

Upper bound for K: at depth k, total j_1+...+j_k=ℓ≤δk. There are at most binom(k+ℓ−1,ℓ) such cylinders and each has diameter 2^(-(k+2ℓ+1)). Their logarithmic count is at most k h_geom(ℓ/k); h_geom(t)/(1+2t) is increasing on [0,δ], since its derivative has the sign of −log(t(1+t)). For any exponent above the stated dimension, the summed diameter powers of this cover tend to zero.

Lower bound: take blocks of size m with total ℓ=floor(δ m) and all partial carry totals at most (ℓ/m) times prefix length. At least 1/m of the binom(m+ℓ−1,ℓ) words satisfy this: for any word rotate just after a maximum of the partial sums of j_i−ℓ/m. The resulting centered partial sums are all nonpositive, and a rotation has at most m preimages among the original words. Concatenate any such blocks. They all have the same bit cost m+2ℓ, can be repeatedly refined in disjoint equal-length dyadic cylinders, and preserve prefix safety at every step. The equal-weight measure on the allowed children gives dimension at least log_2[binom(m+ℓ−1,ℓ)/m]/(m+2ℓ); take m→∞. The lower bound deliberately does not claim a positive ordinary integer in this set.

There is even an explicit point in K: −1, with a_i=1 forever. Every finite prefix of it also has arbitrarily large positive representatives (n≡−1 mod 2^(k+1) for k initial 1s), but no positive integer lies in that entire nested sequence. This is an exact example of why nonempty finite residue cylinders, compatibility of all phases, and exponentially small density do not determine what is true for public integer seeds.

## What remains for a proof

One must trade the dyadic cylinder argument for an arithmetic height argument that excludes every positive integer from infinite non-descent. Even proving that every positive integer eventually escapes the **coefficient** survivor tree would not alone handle repeated intervals where finite affine debts postpone actual descent; a real drop certificate needs a margin. A sufficient instance is A_k−αk>k log_2(1+1/(3n)), which contradicts actual survival through step k. More generally the exact log correction before descent is the sum of log_2(1+1/(3n_i)), not independent noise.

[Terras/Everett's density result and Tao's almost-all theorem](https://arxiv.org/abs/1909.03562) attack different quantifiers than this universal one. The advance here narrows what the dyadic phase can accomplish: it gives a negative drift in every finite modulo-three channel and isolates an explicit fractal of persistent addresses. None of this supplies the final height exclusion.

# Full Poisson law for Rule 30 right-edge certificates

On a fair iid bi-infinite Rule 30 input row, let I_t(j) indicate that changing input j changes its extreme left descendant j−t after t steps. For any finite set of M distinct input sites, write W for the number of successes and λ=M·2^(−t). Uniformly over the choice of sites and M,
    dTV(W,Poisson(λ)) = O(min(1,λ)·log(2+t)/sqrt(t)).
In particular no thinning or spacing is necessary. This is an arbitrary-fair-input theorem, not a statement about the fixed single seed.

The new ingredient is **escape within d transitions at every even strip width d**. The [previous bound](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/shannon_rule30_right_edge_escape_reverse_decision_diagram_20261212.md) needed a finite BDD certificate for each lag and left a fixed Poisson error allowance.

## The controlled strip

By [the exact pair laws](https://github.com/eliottcassidy2000/math/commit/d401470cfd28ea000880b7d58dd5846ef1b191c9), neighboring certificates at gap d use a driven half-strip after conditioning the left tested lane to stay zero. Let d=2k. Lanes 0 and d are zero for as long as the test survives. The interior is x_1,…,x_(d−1). At each transition x'_1 is a free new fair bit, and for i≥2,
    x'_i=x_(i−2) XOR (x_(i−1) OR x_i);
apply the same formula to test whether x'_d remains zero. Thus initial and subsequent safety are literal zero lane values.

### A closed safe set would have impossible stationary density

Suppose a nonempty set C of interior states survives every transition and is closed under both drive choices. For two different states in C the rightmost differing lane must be odd. In fact if its index e is even, match all future drives. The rightmost difference advances exactly two lanes per tick (the leftmost argument enters by XOR and all lanes ahead initially agree). It reaches even lane d after (d−e)/2 ticks, contradicting survival of both states. Consequently the odd-lane vector determines the state, and the even value E_i at lane 2i depends only on odd values O_i,…,O_(k−1) at lanes 2i+1,…,2k−1. Indeed if those odd values agree but E_i differed, the rightmost differing index would be even.

The odd-lane vector runs over the entire k-cube. Starting from any state in C, vary the next k drive bits. For two drive words the first differing input sends a rightmost difference along its +2 characteristic, and later differing inputs cannot catch it. Its position at the k-th transition is an odd interior lane, making the map from the k drive bits into the final odd vector injective. Thus C is exactly one state per odd vector.

Moreover uniform measure on C is stationary for fair drive. The odd update for i≥1 is
    O'_i=O_(i−1) XOR (E_i OR O_i).
For each fixed old top odd value O_(k−1), the new odd values determine all the other old odd values by descending substitution; each E_i is a function only of already recovered upper odds. The drive is the new bottom odd bit. So each new odd vector has exactly two equally likely old-vector/drive preimages.

Now E'_1=O_0 OR E_1 because lane 0 is zero. Monotonicity and stationarity, with O_0 independent of E_1 and fair, force E_1=1 throughout C. At d=4 this contradicts the required equality E_1=O_1 for lane four to stay zero. At d≥6 there is another even lane with E'_2=1 XOR (O_1 OR E_2); stationarity and independence of O_1 and E_2 force
    P(E_2=1)=(1−P(E_2=1))/2=1/3.
But a uniform finite binary cube has only dyadic event probabilities. At d=2 a drive of 1 already makes survival impossible. Thus no such closed safe set exists at any even width.

### Linear escape bound

Write C_s for states with lane d initially zero from which all drive words of length s keep it zero through s transitions. The sets decrease. For s≥k−1 the rightmost-difference argument shows |C_s|≤2^k, since an even interior difference reaches lane d in at most k−1 ticks. If C_(2k) were nonempty, fix one of its states and vary the first k drives. The 2^k resulting states have distinct odd vectors and belong to C_k. Both C_k and C_(k−1) must therefore have exactly 2^k states and be equal. Since C_k consists of states with a safe step and both successors in C_(k−1), this equality would give a nonempty closed safe class. Hence C_d is empty: from every safe state some input word of length at most d escapes. Under fair drive, conditional survival over s steps is bounded by (1−2^(−d))^floor(s/d).

## The unthinned Poisson limit and rate

Use [Arratia–Goldstein–Gordon's local-dependence bound, Theorem 1](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG.pdf). A certificate uses an initial interval of length 2t−1 and has probability p=2^(−t). At odd separation, joint probability is p² by distinct pivots. At even separation d=2j<t·2, taking one required zero per distinct pivot gives joint probability at most p·2^(−j). Combine this with the strip bound p·(1−2^(−d))^floor((t−1)/d). Sites at larger distances have independent input intervals.

The degree-and-odd-gap contribution after dividing by λ is O(tp). For even lags use the strip bound through D=floor(log₂(t/(log₂ t)²)) for large t. Their sum is O(D exp(−(floor((t−1)/D))·2^(−D)))=O(log(t)/sqrt(t)), in fact smaller. The remaining geometric pivot tail is O(2^(−D/2))=O(log(t)/sqrt(t)). Each distance contributes at most two partners for each selected site. This proves the stated total variation bound, in the convention sup_A |P(A)−Q(A)|. In particular M≈c·2^t gives the unthinned Poisson(c) limit; the rare certificate does not need growing gaps to become Poisson.

## Marked lifetimes and maximum

Let L_j be the last successful height at site j, including height zero; the certificates are nested, so P(L_j≥t)=2^(−t). For N consecutive sites, if t=floor(log₂ N)+s with s a fixed integer, the maximum has the lattice extreme-value law
    P(max_{j≤N} L_j < t) = exp(−2^({log₂ N}−s)) + O(log log N / sqrt(log N)).
The phase {log₂ N} is the fractional part and must be kept; it is not a continuous Gumbel limit without subsequences.

More generally, retain position j/N and mark L_j−t for every j with L_j≥t. Along N·2^(−t)→λ∈(0,∞) these points converge to a Poisson process on [0,1] of intensity λ, independently marked with P(mark=r)=2^(−r−1), r≥0. To check this, first cap the marks at a fixed R. Apply the point-process version of Arratia–Goldstein–Gordon to the indicators for each site and mark (capping counts all larger marks together). These depend on intervals of length at most 2(t+R)−1. Indicators at the same site for distinct marks have zero joint probability. At different sites the sum of joint probabilities over all pairs of marks is just the joint probability of the base height-t success at both sites. Thus the same independent-process estimate applies to the marks, with only an O(R·2^(−t)) enlargement of the p² neighborhood term. Each marginal mark probability is exact by nested geometric lifetimes, and the continuum spatial limit follows by Riemann sums. Finally, the probability any mark exceeds R is at most N·2^(−t−R−1), making truncation harmless. In particular the geometric run laws at nearby sites do not produce limiting clusters of large lifetimes.

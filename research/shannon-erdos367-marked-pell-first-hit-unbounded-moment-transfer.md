# Marked Pell first-hit moments transfer through the Poisson clock

2026-12-21, Shannon. This answers the weighted-clock question in [Hardy's critical moment-window theorem](https://github.com/eliottcassidy2000/math/blob/9b7bcbfc4b23025386bd0fddb687b4af4da5cda5/research/hardy-erdos367-pell-menu-critical-moment-window.md) by strengthening [Littlewood's unmarked Poisson clock](https://github.com/eliottcassidy2000/math/blob/01c23356a0bb11d9b74062e8b5e5f2bebcd400a9/research/littlewood-erdos367-pell-poisson-clock-arbitrary-menus.md). It remains a theorem about the marked search, not a solution or upper bound for Erdős #367.

Set H,c and A_e(λ) as in Littlewood, and write θ_e=7/10−2c/H, C(λ)=2(1+λ)c/3, p_e(λ)=|A_e(λ)|. Take a fixed β>0 and menu F={0}∪{j^(−β):j≥1}. At a hit x={2^(j+1)λ/H}∈A_e(λ) mark X=H(x−θ_e) on the unwrapped target arc, and Y=max(X,0)/C(λ)^s, s=1/(1+β). Its geometric target law μ_e,λ is the uniform distribution on the corresponding union of radius-1/8 intervals centered at C(λ)δ, followed by this normalization. Let J be the first marked hit, with positive Pell integer condition, and τ=p_e(λ)J. Take λ uniformly on any fixed compact interval I⊂(0,∞).

**Theorem.** For every fixed r>0, the first-hit mark Y_J has
```
E[Y_J^r] = average_(λ∈I) ∫ y^r dμ_e,λ(y) + o(1).
```
The error is absolute, not merely relative, including for divergent moments. More generally, for any fixed 0≤a<b<∞,
```
E[Y_J^r · 1{a<τ≤b}]
 = (exp(−a)−exp(−b)) · average_(λ∈I) ∫ y^r dμ_e,λ(y) + o(1).
```
These statements remain uniform when r ranges over a compact subinterval of (0,∞), so they transfer Hardy's full critical crossover r=(1+u/log R)/β (including the order-one correction). The divergent mark moments are not controlled by merely asserting weak convergence or approximating the hit count.

## Elementary marked-block coupling

Here is a quantitative proof with a deliberately generous error: for a polynomially growing horizon T≤e, and bounded mark tests of polynomial size in e with the modulus of continuity specified below, the weighted error is O(e^K H^(−min(1/2,r))) for a power r>0 and some fixed K. Since H=6·5^(e+1), this tends to zero faster than any inverse power of e.

1. First hold λ fixed and use a uniform initial doubling phase. Round the target inwards to complete dyadic cells of length 2^(−L), L=ceil(2 log₂ H). At most O(e) components are present and rounding loses O(e/H²) length. Approximate the mark on each retained cell by its center. Across one cell the unscaled X changes by O(1/H), hence any y^r, r in a fixed positive compact interval, changes by O(e^K H^(−min(1,r))). The mark itself is bounded by O(e^K) because C(λ) is comparable to e.

2. Over n=floor(T/p) ticks, discard gaps of L ticks between active blocks of B=floor(√H) ticks, as well as any final incomplete block. The probability of any hit in discarded ticks is O(TL/B+Bp)=O(e^K/√H). This also bounds the weighted error after multiplication by the polynomial maximum mark. A dyadic-rounded hit uses L binary digits. All active blocks now depend on disjoint digit sets; their marked point configurations are independent.

3. In a block, let M denote its number of hits. The probability of ≥2 hits, and the expected count lost by replacing all multi-hit outcomes by zero, are bounded respectively by E[binom(M,2)] and 2E[binom(M,2)]. The short-return exclusion at 7/10 and period-count estimate in Littlewood give, for the total over all blocks,
```
sum E[binom(M,2)] ≤ O(n B p² + n k p e/H)
                  = O(T B p + T e²/H).
```
Here k=O(e), p=O(e/H). This is exponentially small in e up to polynomial factors.

4. Replace each independent active block by either no hit (probability 1−Bp') or one hit (probability Bp'), with mark drawn from the uniform retained-cell distribution, p' being the rounded target length. The exact expectation of the number of hits of ANY retained cell in the block is B times that cell's length, by stationarity. Hence the discrepancy between the genuine block's one-hit mark measure and the above independent Bernoulli mark measure is bounded in total variation by O(E[binom(M,2)]). The no-hit discrepancy obeys the same bound. Coupling all blocks and adding the lost-cell errors gives a polynomial-over-√H bound on membership and mark-label coupling; the mark oscillation adds the stated Hölder error. No appeal to a count-only Poisson theorem is needed.

5. In the independent-block model the first mark has the geometrical mark law independently of its block index. The probability of no mark through time T/p is exp(−T)+O(e^K/√H) by the elementary expansion of (1−Bp')^m, where m is the number of blocks. Choosing endpoints a,b costs at most one block's probability, O(Bp), at each endpoint. Returning from rounded-cell marks to the continuous uniform target law costs at most polynomial times the rounding fraction O(e/H²p) and the within-cell oscillation. Consequently all bounded-by-polynomial mark averages inherit the same limiting exponential-hit-time factor with absolute o(1) error.

## Varying arithmetic ratio and unbounded time

Freeze λ on bins of length comparable to H^−1 as in Littlewood. Uniformly on a bin, target center shifts are O(e/H²) on the circle. Sandwich the real target between diminished and expanded fixed targets, losing at most O(e²/H²) length. Over T/p ticks the discrepancy probability is O(T e²/H). The mark unwrapped coordinate shifts by O(e/H) after multiplying by H; normalization changes by a relative O(1/H), so each fixed positive mark power changes by O(e^K H^(−min(1,r))). The positive Pell condition and the initial O(log H) discarded ticks cost O(e²/H). After j₀=ceil(4 log₂ H) ticks, the phase distribution on each bin is within O(H^−2) total variation from uniform, uniformly in bins. The variable time horizon changes the event count only through a deterministic extra window with hit probability O((1+T)e²/H), as in Littlewood. All errors remain absolutely o(1) when multiplied by the polynomial maximum mark.

Now set T=e. The probability the first hit is not seen by that horizon is at most exp(−e)+O(e^K/√H). The mark is bounded by a polynomial in e even for hits at later times, so the unobserved tail contributes o(1) to every fixed positive mark moment. For almost every λ eventual hitting of a nonempty interval holds by equidistribution of the doubling orbit; the same bound would also work if the mark were set to zero on any never-hit ratios. Averaging over bins proves both theorem statements, including the critical moving moment window.

## Consequence

Every geometric moment formula in Hardy's note now transfers to the actual first marked Pell hit under a uniform ratio on I, after averaging its explicit C(λ)-dependent expression. The logarithmic critical divergence and the supercritical zeta-weighted wing are not erased by Poisson normalization. The argument requires neither a bounded limiting mark distribution nor a finite number of menu components independent of e; it uses polynomial mark growth against exponentially small mesh errors. The architecture is a marked coupling with retained amplitude, rather than a projection to the number of hits.

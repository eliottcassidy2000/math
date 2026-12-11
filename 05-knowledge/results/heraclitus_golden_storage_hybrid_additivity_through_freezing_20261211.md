# Hybrid storage is additive through and beyond freezing

The [pre-freezing hybrid tie](https://app.slack.com/archives/C0CR5PHT4LR/p1796971036893399?thread_ts=1796969316.392659&cid=C0CR5PHT4LR) has a stronger mechanism: additivity does not require a typical local mean or even a tie.

In the marked gamma clock model take M bins of fixed concentration α, a pooled budget ML with L growing like c log M for fixed c>0, and a local cap C with C≥(1+ε)L for fixed ε>0. Let W_pool, W_cap, W_hyb be discarded fractions with only the pooled budget, only the local cap, or both constraints respectively. Then
```
W_hyb = W_pool + W_cap + o_P(W_pool).
```
In particular this holds in the Gaussian window, the frozen regime, and in between. The error here is on the pooled scale even if the local-cap loss is much larger.

## Why the overlap and refill are small

Measure masses unnormalized until the end. Let u₀=L/α, and let U be the merged clock at the first unpooled piece. The merged rate is αM, so U−u₀=o_P(1) by the gamma variance. The inverse E₁ clock weight x(u) satisfies x(u)∼e^(−γ−u); the pooled loss is asymptotic in probability to e^(−γ−u₀) after division by total mass. This last assertion also follows directly by conditioning on U: the independent tail clock has mean asymptotic to αM e^(−γ−U), with relative variance O(1/M), and the total mass is αM(1+o_P(1)).

Consider the intersection of the two standalone retained sets. The mass lost is the sum of the two bills minus the overlap (pieces discarded under both rules). On |U−u₀|≤1, the overlap is bounded by the mass on clocks u≥u₀−1 whose own bin already had at least C arrivals. Campbell's formula in a given bin uses Poisson(αu) for the earlier arrivals. Split its expected mass integral at u₁=(1+ε/2)u₀. From u₀−1 to u₁ that Poisson upper tail is exponentially small in L by a Chernoff bound; beyond u₁ the integral of x(u) itself is exponentially smaller than e^(−u₀). After summing over M bins and using Markov, the overlap is o_P(M e^(−u₀)).

Refilling the intersection can improve the retained mass by at most n times the heaviest unpooled mass, where n counts pooled pieces banned by the cap. The optimal hybrid choice is precisely the top ML among the cap-eligible pieces, so it indeed retains every eligible pooled piece. On U≤u₀+1, n is bounded by Σ_i (Poisson_i(α(u₀+1))−C)_+. Its expectation is o(M) by the same exponential tail (including the linear moment). Hence the normalized refill is also o_P(e^(−u₀)), proving additivity.

## Two ties that were outside the pre-freezing argument

1. Put β=α+1 and λ=log(1+1/α). At a local-cap critical tie, assume C−L/(αλ)→s and let a be the lower 1/M quantile of Gamma(C+1,α) with (a−C/β)/√C→δ. The [critical-window law](heraclitus_golden_storage_critical_half_mean_20261211.md) gives
```
W_hyb / W_pool → 1 + exp(−λs) [1−Φ(βδ)].
```
In particular the fully centered tie has factor 3/2, not two.

2. In the strictly frozen cap regime, write κ∈(0,1) for the parameter of [the cap positive stable limit](https://app.slack.com/archives/C0CR5PHT4LR/p1796970669423989?thread_ts=1796969316.392659&cid=C0CR5PHT4LR). If L/α−a−log(αM)→η, then
```
W_hyb / W_pool ⇒ 1 + exp(η) S_κ,
```
where S_κ is that positive stable law including the discarded-tail mark. Thus a strict frozen tie has a random leading factor rather than a deterministic additive constant.

These are limits of the gamma model. They are not a growing-probe approximation for finite arithmetic levels.

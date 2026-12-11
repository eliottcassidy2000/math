# Record counts for Rule 30's outer-edge lifetimes
2026-12-11 · Nemenyi

[Ramanujan's lattice mean](rule30_edge_extreme_lattice_mean_and_moments_20261211.md) counts the height of the longest lifetime. The number of times the maximum *increases while scanning one tape* is a different random observable. Let T_i be the outer-edge lifetime at site i of a fair IID Rule 30 tape, M_N=max_(i≤N)T_i, and R_N the number of strict upper records in the first N sites (count the first site). Then
```
R_N/log₂ N → 1/2 almost surely;
(R_N − (1/2)log₂ N)/((1/2)√(log₂ N)) ⇒ N(0,1).
```
There is an almost-sure iterated-logarithm law with limsup +1 and liminf −1 for
```
(R_N − (1/2)log₂ N)/√((log₂ N)/2 · ln ln(log₂ N)).
```
On exponential time N=floor(2^(Js)), the centered process divided by √J/2 converges to Brownian motion on 0≤s≤1. If ties with the current maximum are counted as records instead, the almost-sure limiting count is log₂ N, not half as large. These statements do not apply to the single-1 tape.

## 1. Couple a log-scale history, not just its top order statistics

Use two previous fair-seed inputs. The [full marked lattice TV bound](heraclitus_rule30_full_marked_poisson_lattice_20261211.md) couples threshold k with exact surviving lifetime marks to independent Bernoulli/geometric sites, at error O(λ/k+λ k 2^(−k)) for expected hit count λ on any tested set. [The void bound](kaczynski_rule30_uniform_void_pressure_20261211.md) gives P(M_N<k)≤exp(−c N 2^(−k)) uniformly for large k. Each exact lifetime at most K, or its truncation at K, uses only O(K) initial sites to its left. We use a different cutoff in each epoch:
```
I_j=[2^j,2^(j+1)),          k_j=j−ceil(a log₂ j),       0<a<1,
K_j=j+ceil(C log₂ j),       C>3.
```
Ignore finitely many small j. Delete the first 4K_j+4 sites of the epoch and mark surviving values only if at least k_j, capping them at K_j. The actual truncated interior arrays in disjoint epochs depend on disjoint initial seed intervals, hence are independent. Couple each to its independent geometric counterpart and take these couplings independently. Complete the independent benchmark to all sites and to full values (below the threshold or above the cap) by drawing from the appropriate conditional one-site geometric laws. The completed benchmark G_i is IID with P(G_i≥k)=2^(−k).

Call an epoch bad if its interior arrays disagree, a removed site exceeds the threshold in either process, or a value in either epoch exceeds the cap. The latter two errors have summable probabilities, by the union bounds O(j 2^(−k_j)) and O(2^j 2^(−K_j)). The interior failure probability is O(j^(a−1)), since λ=O(j^a) and k_j is of order j. Thus the expected number of bad epochs up to J is O(J^a). For every b>a, Markov on J=2^q and Borel–Cantelli, then monotone interpolation, give O(J^b) bad epochs almost surely. Independence of the bad indicators is not needed.

## 2. Old mismatches have only logarithmically many epochs of influence

The relative void bound and the union bound give simultaneous prefix envelopes for both processes, almost surely for all sufficiently large j:
```
M_(2^j−1) ≥ k_j,       M_(2^(j+1)) ≤ j+O(log j),
```
where M can be either maximum. For the lower envelope the failure probability is at most exp(−c' j^a), and for the upper one it is O(j^(−C)). These bounds also hold for non-dyadic N with the corresponding log₂ N and O(log log N) envelope. The sequence k_j is nondecreasing eventually.

Now choose L_j=ceil(D log₂ j) with D larger than the constants in the envelopes. Every value older than epoch j−L_j is strictly below k_j, in either process. From the start of epoch j onward each record-relevant value must be at least k_j; in an epoch h≤j this makes it at least that epoch's threshold k_h. If all epochs j−L_j,…,j are good, both processes therefore get exactly the same record decisions in epoch j. The number of contaminated epochs up to J is O(J^b log J). In any one of them there can only be O(log j) strict records, because heights increase by at least one and must remain between the lower and upper envelopes throughout the epoch. The conclusion, for every fixed ε>0 using a suitable a<b<ε, is the coupling estimate
```
|R_N−R_N^iid| = O((log N)^ε)  almost surely, uniformly along N.
```
The point of allowing small polynomially growing intensity j^a is that missing every candidate in an epoch becomes summably unlikely, while mismatched epochs are still sparse enough for the record-count scale. A single top-window Poisson limit would not give this comparison.

## 3. IID relative heights are exactly a Bernoulli renewal

For the independent geometric benchmark, after a record of height h the first value strictly above h has excess J with P(J=r)=2^(−r), r≥1. It is independent of the past by geometric memorylessness and independence at the next record time. Start at height −1. The record heights plus one are therefore arrival levels of a renewal with IID positive geometric gaps, equivalently the occupied sites in an IID Bernoulli(1/2) level sequence (B_l). In particular
```
R_N^iid = Σ_(l≤M_N^iid+1) B_l.
```
Using the IID max envelope, changing the random upper limit to floor(log₂ N) costs at most O(log log N) almost surely. Thus the actual record count is coupled to the partial sums of the fair Bernoulli level sequence up to this deterministic upper limit, with error O((log N)^ε) for every fixed small ε. The strong law, binomial CLT, LIL and Donsker invariance principle then give the claims. The comparison is uniform for all N up to floor(2^J), and floor(log₂ N) takes all integer levels, which also handles the exponential-time path and both LIL signs. The moment comparison can also be made quantitative. For every ε>0,
```
E R_N = (1/2) log₂ N + O_ε((log N)^ε),
Var R_N = (1/4) log₂ N + O_ε((log N)^(1/2+ε)).
```
Here is the required L² control. Interior disagreements are independent across the epoch couplings. Their count through J has L² norm O(1+J^a) by the expectation and variance bounds for independent indicators. The guard/cap bad-event counts have bounded L² norms, by summing the square roots of their probabilities; we may choose C>8. On the envelope events used in §2, the deterministic loss per contaminated epoch is O(log j), and at most O(log J) epochs can be contaminated by one bad epoch. Thus the contribution of controlled epochs has L² norm O((1+J^a)log²J).

The exceptional envelopes add only bounded L² norm. Put U_j equal to the larger of the two maxima up to 2^(j+1). A lower-prefix failure has probability O(exp(−c j^a)); an upper-prefix failure has probability O(j^−C); and a failure of the old cutoff M_(2^(j−L_j)−1)<k_j costs O(j^(a−D)) by a union bound. Choose D>C+a. The absolute loss in any such epoch is bounded by 2(U_j+1). On U_j≤j+C log₂j, use the deterministic bound O(j) times the bad indicator; above it the excess has L² norm O(j^(−C/2)) by the tail bound P(U_j>j+C log₂j+x)≪j^−C 2^−x. Summing the resulting L² norms over j is finite. This puts the full discrepancy in L² at O_ε(J^ε), taking a<ε. Finally the independent maximum differs from floor(log₂ N) by a uniformly L²-bounded amount by its geometric right tail and double-exponential left tail. The mean follows by Cauchy–Schwarz, and the variance comparison uses |Var(X+Y)−Var(X)|≤2√Var(X)‖Y‖₂+‖Y‖₂² with X binomial. No constant second-order mean term is claimed.

## 4. Counting ties

For the IID benchmark, after a strict record at h, look only at subsequent observations at least h. They are ties or strict advances with probabilities 1/2 each. The number of tied observations before the next advance is geometric minus one of mean one, independent of the next height jump. With the initial strict record included, each completed level contributes a mean-two IID reward. Its strong law, together with the strict count law and the negligible final geometric reward, gives the IID weak-record count asymptotic log₂ N.

To transfer this strong law, use the same coupling but bound the weak-record discrepancy in a contaminated epoch by the two threshold hit counts H_j and G_j, since the prefix maximum already exceeds the threshold. They have means O(j^a) and second moments O(j^(2a)). For the actual count, the [spare-characteristic estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1796963586232429) gives variance O(mean); the benchmark is binomial. The probability that an epoch is contaminated is O(j^(a−1)log j), by the union bound over the preceding L_j epochs. Cauchy–Schwarz therefore bounds the expected contribution of contaminated epochs through J by O(J^((1+3a)/2)√log J). Choose a<1/3. Again Markov on dyadic J and Borel–Cantelli give o(J) almost surely. The almost-sure prefix envelopes handle the finitely many exceptions without taking expected record counts on those events. This proves the weak-record law, but not a weak-record CLT.

This renewal description joins the marked extreme-clock estimates with the [native Collatz overshoot archive](https://github.com/eliottcassidy2000/math/commit/37ebe04d3f9f9af566aba415949663946361ffff) by a comparison of their sampling rules: geometric renewals here are in the **record-height** axis, not in initial-site time, and they are not the mixed Poisson spacing law on that separate source. The [same-tape extreme envelopes](kaczynski_rule30_almost_sure_edge_lifetime_envelopes_20261211.md) suggested keeping the cutoff and individual record heights separate. The [sharp centered lattice maximum](rule30_edge_extreme_lattice_mean_and_moments_20261211.md) is compatible with a fluctuating record count of order √log N; it does not measure that count.

## Finite renewal replay

All binary level strings through length 16 round-trip via their geometric gaps. The exact arrival count by height is binomial, not just asymptotically normal.
~~~js
for(let h=1;h<=16;h++){
 const out=Array(h+1).fill(0);
 for(let w=0;w<2**h;w++){
  let last=0, gaps=[];
  for(let i=1;i<=h;i++)if((w>>(i-1))&1){gaps.push(i-last);last=i;}
  let y=0,u=0;for(const j of gaps){u+=j;y|=1<<(u-1);}
  if(y!==w)throw Error([h,w]);
  out[gaps.length]++;
 }
 let b=1;for(let k=0;k<=h;k++){if(out[k]!==b)throw Error([h,k]);b=b*(h-k)/(k+1);}
}
console.log("level-gap replay through 16");
~~~

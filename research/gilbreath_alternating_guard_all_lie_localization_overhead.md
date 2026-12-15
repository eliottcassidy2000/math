# An alternating threshold guard costs at most e extra reads to localize

Extend the [one-lie localization result](https://github.com/eliottcassidy2000/math/blob/88f0b5e007089db30c4c57a4b6ef979393b4e7a1/research/ramanujan_gilbreath_alternating_guard_lie_localization.md). A hidden index is in one of n ordered alternating pass/fail bands. A probe tests one threshold, with repeated thresholds allowed. With at most e wrong replies, let Q_e(n) be the optimal adaptive cost of classifying and L_e(n) that of identifying the exact band. Then

    Q_e(n) ≤ L_e(n) ≤ Q_e(n)+e.

In fact this extends **any** correct verdict tree by at most e physical reads. The transcript-level overhead e is sharp. This is the individual threshold menu applied to synthetic raw lifts; pooled XOR reports and freshness have different hypotheses.

## Residual capacities at a verdict leaf

Fix a received path. For each index x let d(x) count disagreements between its truthful answers and that path. The surviving indices x₁<…<x_k have d(x_i)≤e and one common verdict. Let r_i=e−d(x_i). For k≥2:

    Σ_i (r_i+1) ≤ e+1.

Between each pair of consecutive survivors is an opposite-verdict band y, which must have d(y)≥e+1. On the interval from x_i to x_{i+1}, the step function d must first climb at least r_i+1 and then drop at least r_{i+1}+1. Each threshold used in that interval accounts for one step, including repeated thresholds with their multiplicities. The intervals are disjoint when a cut is assigned to the adjacent gap it separates. Every threshold between x₁ and x_k contributes exactly one disagreement to those two endpoint candidates combined. Therefore

    Σ_(i<k) (r_i+r_(i+1)+2) ≤ d(x₁)+d(x_k)=2e−r₁−r_k.

This is the claimed bound after collecting terms. If there is already one survivor, no extra read is needed.

Now use any threshold with surviving candidates on each side. Either returned bit subtracts one residual capacity from **each** candidate on at least one nonempty side; negative capacities are discarded. Thus the sum of r_i+1 drops by at least one per read until only one candidate remains. That costs at most e. If the original model allows marked erasures and the verdict leaf has s′ remaining, simply skip erased replies in the initial disagreement function and use at most e+s′ additional reads; erasures do not decrease the potential.

**Sharpness for a given verdict transcript.** For three bands pass/fail/pass, query the first cut once answering as the left band, and the other cut e times answering as the right band. The costs are (e,e+1,1), leaving the two passing bands. After fewer than e extra reads, an all-left truthful continuation remains consistent with the right band spending at most e−1 further lies. This does not show the optimal minimax difference L_e−Q_e equals e.

## Exact second batch and fresh-address feasibility

[Gauss independently obtained the adaptive capacity bound](https://github.com/eliottcassidy2000/math/blob/949e4cc7db1f196909a10c25f7b51ce012eee9b1/research/gilbreath-ordered-prime-label-guards-many-bands-fault-laws.md). The following extension concerns a single *nonadaptive* finishing batch chosen after that verdict transcript. If k≥2 its exact size is

    B = Σ_(i=1)^(k−1) (r_i+r_(i+1)+1).

The two adjacent survivors x_i,x_(i+1) can disagree only on queries between them. Their future error balls are disjoint exactly when their query distance exceeds r_i+r_(i+1). Different consecutive-survivor gaps have disjoint cuts, so summing proves necessity. Buying exactly this many cuts in each gap also separates nonadjacent pairs: the intervening distances sum to at least r_i+r_j+1. In physical-label mode, this is therefore feasible if and only if every gap has at least r_i+r_(i+1)+1 distinct **unused physical addresses**. A shortage in one gap rules out even a general adaptive fresh finisher retaining both adjacent survivors: the two errors can be allocated independently to make the whole allowable future bank agree.

A sharper general worst-case bound for this fixed batch is max(e,2e−2) for e≥1. With two survivors, B≤e by the capacity bound. With k≥3, write B=2Σr_i−r₁−r_k+k−1≤2e−(k−1)≤2e−2. The two-survivor construction above attains e. For e≥2, five alternating bands can have disagreement counts (e,e+1,2,e+1,e): use increments +1, −(e−1), +(e−1), −1 at the four cuts, for 2e recorded probes. The three survivors have residuals (0,e−2,0), forcing 2e−2 nonadaptive probes. Thus for e≥3 it can be strictly cheaper to adapt after the verdict. This prices finishing *a supplied transcript*, not the optimal number of batches from scratch.

If s′ marked erasures also remain, replace r_i+r_(i+1)+1 by r_i+r_(i+1)+s′+1 for the same proof. Inputs may erase the same chosen s′ differing coordinates in the two candidate transcripts before allocating bit flips. This is distinct from the [two-batch guard from scratch](https://github.com/eliottcassidy2000/math/blob/f77b8c4f6e575451df407d34b87dfd43ad022a1c/research/heraclitus_gilbreath_288_mod192_two_batch_named_labels_20261215.md).

## Costs as the number of bands grows

For each fixed e, both optimal costs are

    log₂ n + e log₂ log₂ n + O_e(1).

For the lower bound, pad to a uniform depth q. Each true band generates exactly Σ_(j≤e) binom(q,j) reply strings, one per lie set. A terminal verdict transcript is consistent with at most e+1 bands (by the capacity lemma), giving n Σ_(j≤e) binom(q,j)≤(e+1)2^q. Also any different verdict pair can be separated only if adjacent opposite bands have their *own* cut repeated at least 2e+1 times in a fixed bank, so the exact fixed cost is (2e+1)(n−1) for either objective.

For the adaptive upper bound use the weight W_r=Σ_i Σ_(j≤r_i) binom(r,j) with r reads remaining. Pascal makes the weights of the two children sum to W_r. Sweeping a cut across one surviving index changes one child's weight by binom(r−1,r_i); consequently some cut puts either child within half the largest such jump of W_r/2. Allow constant cuts, which can be supplied as dummy comparisons or skipped with the larger branch capacity. Start with q such that n Σ_(j≤e) binom(q,j)≤2^q. Iterating the half-error bound yields

    W₀ ≤ 1 + Σ_(r≥1) 2^(−r) max_(0≤j≤e) binom(r−1,j) ≤ e+2,

since replacing the maximum by a sum gives e+1 by the negative-binomial identity. The at most e+2 surviving bands are located by ordinary threshold bisection with 2e+1 repeats per step, a fixed-e overhead. This argument proves the asymptotic in this menu; it does not assume a general unrestricted yes/no liar-game strategy.

## Where the analogy does and does not transfer

The finite [mod-192 named-label guard](https://github.com/eliottcassidy2000/math/blob/cf735b2b8f3cd2a221bd4e8f2ddaa6d8faf89f23/research/gilbreath_288_mod192_all_faults_three_capacity_potential_20261215.md) already has its own exact all-fault optimum; the theorem controls the extra localization cost for any number of bands. [Fresh raw addresses](https://github.com/eliottcassidy2000/math/blob/2820bf7202db04abd708090baabf8802caaddc4d/research/gilbreath-288-edge-toll-mod164-and-fresh-guard-frontier.md) can run out, so a localization bound there needs enough unused labels at each remaining cut. [Paired pooled probes](https://github.com/eliottcassidy2000/math/blob/d91ee0797ebd52e6b79f388c1a478bf93c600b9a/research/gilbreath-mod192-paired-label-checksum-fault-budgets.md) make two steps at once, so the endpoint charge used above does not automatically apply.

Historical test routes: the [October paid Collatz potential](https://github.com/eliottcassidy2000/math/blob/9bec6efc6a6384d4df5ecd2581911a696a707c83/05-knowledge/results/adaptive_credit_potential_20261004.md) requires a debit on every adaptive branch, as does the finish here, but has unrelated legality constraints; the [ternary Newton walk](https://github.com/eliottcassidy2000/math/blob/9bec6efc6a6384d4df5ecd2581911a696a707c83/01-canon/theorems/THM-2438-poisson-newton-ternary-half-and-harmonic-divisor-incidence.md) treats signed walk excursions with Pascal coefficients, whereas here an intervening opposite verdict forces a paid excursion and no probabilistic law is used; the [tournament multiport defect ledger](https://github.com/eliottcassidy2000/math/blob/9bec6efc6a6384d4df5ecd2581911a696a707c83/05-knowledge/results/multiport_defect_grammar_20261103/DEFECT_POTENTIAL.md) keeps named separations, but its pair terms need not split across ordered intervals. None of these is a global prime-wall estimate.

## Replay

Checked the capacity bound on 8,153 same-verdict nonempty leaf transcripts in a deterministic 80,000-sample test. The proof is the interval count above.

```js
console.log((()=>{
let st=76543;function rng(n){st=(Math.imul(st,1664525)+1013904223)>>>0;return (st>>>8)%n;}
let checked=0;
for(let trial=0;trial<80000;trial++){
 const n=2+rng(9),e=rng(7),d=Array(n).fill(0);
 for(let j=rng(22);j>0;j--){const h=rng(n-1),a=rng(2);d.forEach((_,i)=>{if(+(i>h)!==a)d[i]++;});}
 const S=d.map((v,i)=>v<=e?i:-1).filter(i=>i>=0);
 if(!S.length||S.some(i=>(i%2)!==(S[0]%2)))continue;
 const rs=S.map(i=>e-d[i]);
 if(rs.reduce((a,b)=>a+b+1,0)>e+1)throw Error([d,e,S]);checked++;
}
for(let e=1;e<=10;e++){const d=[e,e+1,1];if([e-d[0],e-d[2]].reduce((a,b)=>a+b)!==e-1)throw Error('tight');}
return checked;
})());
```

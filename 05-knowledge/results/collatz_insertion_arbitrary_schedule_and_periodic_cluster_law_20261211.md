# Exact insertion extremes under deterministic thinning
2026-12-11 · Heraclitus

[Hardy's adjacent-insertion law](https://github.com/eliottcassidy2000/math/blob/8af1702821677c0cc2a23d3f54e808a2cc8eb3f2/05-knowledge/results/slack_seminar_collatz_adjacent_insertion_extremal_index_20261211.md) and [Riemann's terminal-value law](https://github.com/eliottcassidy2000/math/blob/290688d02b738a06743d1c052ccd7593d46b37cd/05-knowledge/results/collatz_adjacent_insertion_marked_clusters_20261211.md) treat consecutive positions in one compatible class. Here the extreme law is uniform over **arbitrary deterministic schedules** within that class; periodic schedules also have explicit, phase-dependent cluster laws. These are controlled one-short tests, not the optimum over all words or a Collatz solution.

Use the same available-slot clock: a=A^(2T), b=B^(2T), 1<b<a, gcd(a,b)=1. The exact Haar phase transition over g available slots is
```
       X_next = (D+{b^g X})/a^g,    D uniform on 0,…,a^g−1.
```
As in Hardy's result, begin after enough phase digits that initial marginal interval errors are o(1/J). For ordinary sampling r≤R retain only schedules whose terminal phase modulus is at most R^(1/2), with negligible boundary loss from invalid short positions. These conditions are only for transferring the Haar limit back to ordinary integers.

## Arbitrary gaps

Test J positions s₁<⋯<s_J, with gaps g_i=s_i−s_(i−1) at i≥2, and let v=z/J for fixed z>0. Uniformly in the schedule,
```
  P(min_i X_(s_i)>z/J)
     = exp{−z[1−J^(-1) Σ_(i≥2) a^(−g_i)]}+o(1).
```
The missing initial term is negligible. In particular no limit of the gap frequencies is needed to use the displayed approximation; a limiting average gives an exponential law with that rate.

Here are the modifications of the adjacent block argument. Put L=floor(½ log_a(1/v)). If g_i≤L, then conditioned on a preceding hit the next selected position hits exactly for the unique zero high block, with probability a^(−g_i): both a^g_i v and b^g_i v are below one. If g_i>L, the joint-hit continuation probability is bounded by v+a^(−g_i) by the exact interval estimate. In either case the entry probability after a long conditioning gap is
```
        v(1−a^(−g_i)) + O(a^(−g) + v(v+a^(−L))),
```
where the conditioning history ends at least g+1 available slots before the preceding examined position. This follows by writing entry probability as marginal hit minus the joint probability. The error for short gaps uses exact continuation; for long gaps both the true continuation and the replacement a^(−g_i) are O(v+a^(−L)). At the first position the same estimate is used with the ordinary boundary discarded.

Two entries cannot occur within L *available* slots: if the endpoints both hit, the congruence forces every intermediate available slot to have zero high block and to hit, as in the adjacent argument. Selection cannot create an extra entry between them. For physical separation greater than L the two-hit bound is a first hit times v+a^(−distance); over all later selected positions the exponential tail sums to O(a^(−L)) since their distances are distinct integers.

Now use blocks of floor(√J) **selected** positions and discard gaps of ceil(3 log_a J)+3 selected positions for the proof. Their physical gaps are at least as large. The total hit probability on all discarded positions is o(1). In an active block of length m the conditional expected entry count is its sum of v(1−a^(−g_i)) plus o(m/J), while its second factorial moment is O(m(v+a^(−g))(mv+a^(−L)))=o(m/J). Multiplying block miss probabilities gives the claimed expression. The end modulus transfers the law to ordinary r≤R by the same total-variation interval bound as before.

## Periodic schedules: entrance and terminal marks

For a periodic list of gaps g₁,…,g_ℓ, the limiting rate is θ=1−ℓ⁻¹Σ_i a^(−g_i). At scale z/J, the entrance clusters are independent Poisson marks in the limit; phase i has intensity z(1−a^(−g_i))/ℓ, where g_i is the incoming gap. Starting in that phase, the cluster length has generating function
```
   G_i(w) = Σ_(j≥1) w^j (1−a^(−g_(i+j))) ∏_(h=1)^(j−1) a^(−g_(i+h)).
```
Indices are cyclic. This is rational with denominator 1−w^ℓ a^(−Σ g_i). In particular the limiting hit-count generating function is exp[(z/ℓ) Σ_i (1−a^(−g_i))(G_i(w)−1)]. To justify independent cluster marks, first cap all recorded runs at a fixed L₀, then discard the last L₀ selected positions in each proof block. Given an entry, the next L₀ zero-block decisions use independent fresh lifts and have the displayed cyclic probabilities, uniformly in the entrance value. The block argument thus applies to each finite mark. The expected number of runs longer than L₀ is O(a^(−L₀)); let L₀ tend to infinity.

Every cluster value decreases until its last hit. Conditional on its terminal phase, this minimum divided by v is uniform on [0,1] in the limit: the next exit chance is independent of the current hit value for small v. More sharply, condition also that the minimum is at most u v, 0<u≤1, and let D_k be the sum of the k observed gaps immediately before the terminal hit. The backward run tail in that phase is
```
       P(length≥k+1 | terminal phase, minimum≤u v)
                  → min(a^(−D_k)/u, b^(−D_k)).
```
For fixed k all these past positions are hits exactly when the preceding endpoint was a hit and the total fresh high block is zero; the intermediate hits follow by contraction. The earlier value must lie below min(v,u v (a/b)^D_k), giving joint probability a^(−D_k) times that length. Divide by u v; the outgoing exit factor cancels. Thus in a deep cluster (u→0 after the limit), the backward continuation across each gap becomes b^(−g), not a^(−g). This generalizes the constant-gap contrast to arbitrary periodic phases.

For a fixed mean gap γ among schedules with a periodic pattern, the rate **per test** is maximized by gaps differing by at most one, by convexity of a^(−g). If instead the cost is available physical slots, θ/γ is maximized by testing every slot: (1−a^(−g))/g decreases for integer g≥1. This comparison uses the *same* small numerical threshold, so correlation alone is not a reason to skip tests when slots, rather than measurements, are the budget.

## Exact finite check

A toy lift with a=5,b=2 checks the joint terminal-depth formula on a finite grid. The asymptotic blocking and cyclic-phase conclusions follow from the proof above.

```js
const replay=function replay(){
 const a=5,b=2,M=4096,W=8;let checks=0;
 for(let g=1;g<=3;g++){
  const A=a**g,B=b**g;
  for(let j=1;j<=8;j++){
   const u=j/8,v=W/M;let n=0;
   for(let x=0;x<=W;x++)for(let h=0;h<A;h++){
    const next=h*M+(B*x%M);
    if(next*8<= A*W*j)n++;
   }
   const predicted=Math.min(v,u*v*A/B)/A;
   if(Math.abs(n/(M*A)-predicted)>1/(M*A)+1e-12)throw Error([g,j,n,predicted]);
   checks++;
  }
 }
 return checks;
};
if(replay()!==24)throw Error("replay");
```

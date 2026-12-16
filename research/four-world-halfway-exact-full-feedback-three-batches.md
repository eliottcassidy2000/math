# Three batches attain exact full feedback at the four-world halfway profile

In the [four-world equal-distance family](https://github.com/eliottcassidy2000/abstract-structures/commit/13374897c81270dbfdda60a9dcf790ea5ad114f9), take t=2n wrong replies, n flags shared by all three rivals, n flags in each pair group, and n+1 in each private group. The baseline is all zero; the task is baseline versus any rival, not to name the rival. Every flag is physical and can be used only once.

For every n≥1, the exact budgets are:

| Allowed batches | Worst-case reads |
|---|---:|
| One | 7n+3 |
| Two | 6n+2+ceil((n+1)/7) |
| Three or unrestricted feedback | **6n+2** |

The fixed and two-batch entries are the previously proved [family fixed count](https://github.com/eliottcassidy2000/abstract-structures/commit/13374897c81270dbfdda60a9dcf790ea5ad114f9) and [global halfway two-batch optimum](https://github.com/eliottcassidy2000/math/blob/7afe84da1e628fd18c365c76072fa035e2cabf77/research/weil-four-world-halfway-global-two-batch-optimum.md). The new exact entry shows that one more batch removes the entire two-batch penalty. At twelve lies the fixed/two-batch/three-batch costs are **45/39/38**.

## Lower bound from just two rivals

Keep the baseline and any two rivals. They have exactly 2n=t shared flags (the all-rival group plus their mutual pair group). An adversary answers one on shared flags and zero on all other flags until the first rival is eliminated. The baseline remains possible because the shared stock is at most t. The first elimination needs t+1 private reads for that rival. Let c shared flags and p private flags of the other rival have been read then. At least c+(t+1)+p reads have occurred, and the surviving pair still has residual lie budgets t−c and t−p. To separate two words with those budgets takes at least 2t+1−c−p further differing queries: until then an online adversary spends their discrepancy allowances separately. Thus the total is at least 3t+2=6n+2. The argument only restricts the permitted worlds and so also bounds the original four-world game.

## Upper bound: strip the shared flags, then use the unequal private budgets

As the first batch, read the n all-rival flags and all 3n pair flags. Write xᵢ for the number of ones in the opened pair omitting rival i, w=x₁+x₂+x₃, and r for the number of zeros on the all-rival group. The baseline and rival i now have remaining lie budgets
```
a = n − w + r,
b_i = w − 2x_i − r.
```
A negative budget rules out that world; stop if the category is already determined. In particular for every surviving pair a+bᵢ+1 = n−2xᵢ+1 ≤ n+1, so the private stock suffices.

* **One surviving rival.** Its private group resolves the pair in at most n+1 reads.
* **Two surviving rivals i,j.** In the second batch read a+bᵢ+1 and a+bⱼ+1 of their private flags. The total is 2n+2−2(xᵢ+xⱼ) ≤ 2n+2.
* **Three surviving rivals.** In the second batch read bᵢ+1 from each private group. If it produces W ones in total, rival i can survive only if its own group has strictly more than W/2 of those ones: its mismatch count in this batch is (bᵢ+1)+W−2Wᵢ. At most one rival survives. For that rival, its and the baseline's combined remaining discrepancy allowance plus one is a−2(W−Wᵢ), at most a. Use that many fresh flags in its private group in the third batch, if still needed. Across these two batches the budget is at most a+Σ(bᵢ+1)=n−2r+3 ≤ 2n+2; the private group has at least a spare slots after its bᵢ+1 opening.

The total is at most 4n+(2n+2), which matches the three-world lower bound. The second-batch policy is deliberately not always the same: when two rivals survive, the unused pair groups have all been exhausted and the two exact private thresholds already fit. The distinction allows the third stage only in the three-rival branches. This proves a read-model result, not a prime-occurrence statement.

The following finite sanity check evaluates all aggregated first replies through n=20; the inequalities above do not depend on the check.

```js
for(let n=1;n<=20;n++)for(let x=0;x<=n;x++)for(let y=0;y<=n;y++)for(let z=0;z<=n;z++)for(let r=0;r<=n;r++){
 const X=[x,y,z],w=x+y+z,a=n-w+r;
 if(a<0)continue;
 const L=X.map(u=>w-2*u-r).filter(b=>b>=0);
 if(L.some(b=>a+b+1>n+1))throw Error('private stock');
 const q=L.length<3?L.reduce((s,b)=>s+a+b+1,0):a+L.reduce((s,b)=>s+b+1,0);
 if(q>2*n+2)throw Error('completion cost');
}
```

## Extension: the complete four-world interpolation

Let t≥1 and 0≤s≤t. The full family has s all-rival flags, b=t−s flags in each pair group, and s+1 flags in each private group. The exact unrestricted adaptive depth is
```
max(3t+2, t+3s+3),
```
and **at most three batches always suffice**.

For the first lower bound, the two-rival proof above is unchanged: the two rivals share s+b=t flags. For the second lower bound, follow the fictitious transcript that answers one on all-rival flags and zero elsewhere. The baseline stays live because s≤t. A winning reader has a first query on this path after which every rival has been eliminated. Immediately before this decisive query, let c be the number of all-rival reads and X the number of other reads. Let i be any rival eliminated by the decisive query. It has exactly t discrepancies so far; the baseline has c. On the fictitious transcript including the decisive query, the rivals received at least 3(t+1) total discrepancies. No all-rival flag contributes to that total, and the only double charges are on the at most 3b pair flags. Thus X+1≥3(t+1)−3b=3s+3. Instead of following the fictitious last reply, keep the baseline and i both live for another t−c differing replies, answering truthfully for i and spending the baseline's remaining lies. Agreement replies can be truthful for both. The reader thus needs at least t−c+1 further reads, and its total is at least X+c+t−c+1≥t+3s+3. The chosen rival is determined by simulating only the deterministic fictitious path before branching.

For the upper bound open all pair and all-rival flags, in 3t−2s reads. Keep the notation w,xᵢ,r from the halfway proof, with r now counting zeros among the s all-rival flags. The remaining budgets are
```
a = t − s − w + r,
b_i = 2s − t + w − 2x_i − r .
```
The private pair demand is a+bᵢ+1=s−2xᵢ+1≤s+1. With one rival alive the tail costs at most s+1. With two it costs 2s+2−2(xᵢ+xⱼ)≤2s+2 in one batch. With three, the same two private batches cost at most a+Σ(bᵢ+1)=5s−2t−2r+3. Adding the opening gives the claimed maximum.

Comparing with the [entire two-batch formula](https://github.com/eliottcassidy2000/math/blob/ceb38140e31ad6fe91c43f5f57be962f7af17df7/research/weil-four-world-entire-isometric-family-global-two-batch-optimum.md), the number of batches needed for the full-feedback optimum is **one** at s=t; **two** for s<t and 13s<6t; and **three** for s<t and 13s≥6t. At the pair-heavy endpoint s=0 this also closes the unrestricted lower bound that was separate from the [two-batch endpoint proof](https://github.com/eliottcassidy2000/abstract-structures/blob/26f9184233f7c65c6bd55fd85bf491cfc3ccbd8b/abstract-concepts/four-world-pair-heavy-endpoint-exact-two-batch-budget.md).

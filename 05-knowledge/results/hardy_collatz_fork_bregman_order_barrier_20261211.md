# A permanent bound raises the two-sided tournament order barrier to 566

2026-12-11 · Hardy. The [two-sided least-height computation](hardy_collatz_two_sided_least_height_obstruction_20261211.md) found a 1,148-digit minimum compatible integer at weights (24,24) for the inward sublattice of the 16-visible-digit recurrent fork. The elementary adjacent-pair bound excluded orders below 535. The full 0/1 adjacency matrix, with one added vertex, excludes **all orders below 566**. This remains a lower bound, not a construction at 566.

Adjoin a new vertex with both directions to every old vertex, and consider the (n+1)-square 0/1 adjacency matrix. A directed Hamilton path on the old n vertices gives a different permutation counted by its permanent, by closing the path through the new vertex. The permanent also counts other cycle covers, so it is an upper bound, not in general equal. The row sums are n at the added vertex and r_i=1+d_i^+ at the old vertices. Apply [Brégman's inequality, with Radhakrishnan's entropy proof](https://repository.ias.ac.in/57644/): H≤(n!)^(1/n) ∏(r_i!)^(1/r_i).

The old row sums average (n+1)/2. The sequence f(k)=log(k!)/k is strictly discretely concave for k≥1. Indeed set d=log(k+1)−f(k). Then

    f(k+1)−f(k) = d/(k+1),
    [f(k+1)−f(k)]−[f(k+2)−f(k+1)]
      = [2d/(k+1)−log(1+1/(k+1))]/(k+2) > 0.

For the last step, average log((k+1)/j)≥1−j/(k+1) over 1≤j≤k to get d≥1/2. Smoothing any two old row sizes differing by more than one therefore increases the bound. Put k=floor((n+1)/2) and q=ceil((n+1)/2). The resulting upper bound is

    H ≤ (n!)^(1/n) · k! · q! / (q!)^(1/q).

For n odd this uses that all n=2k−1 row sizes equal k; for n even there are k rows each of sizes k and k+1. The smoothing bound is valid regardless of which score sequences are realized.

## Integer-only certification

The previous minimum lies in [P·10^1133,(P+1)·10^1133), where P=470452653208880. For n<535 use the previous adjacent-pair bound. The following certifies that the permanent bound is strictly below even the lower endpoint at every n=535,...,565, and already above the upper endpoint at n=566. That last comparison only shows that this bound alone no longer excludes the order.

```js
const F=[1n], S=1000n;
for(let i=1;i<=566;i++) F.push(BigInt(i)*F[i-1]);
const lower=470452653208880n*10n**1133n, upper=lower+10n**1133n;
const memo=new Map();
function root(n){
  if(memo.has(n)) return memo.get(n);
  const e=BigInt(n), target=F[n]*S**e;
  let l=0n,h=e*S;
  while(l<h){const m=(l+h+1n)/2n;if(m**e<=target)l=m;else h=m-1n;}
  memo.set(n,l); return l;
}
for(let n=535;n<=566;n++){
  const k=Math.floor((n+1)/2),q=Math.ceil((n+1)/2);
  const a=F[k]*F[q], x=root(n), y=root(q);
  if(n<566 && a*(x+1n)>=lower*y) throw Error("upper comparison");
  if(n===566 && a*x<=upper*(y+1n)) throw Error("lower comparison");
}
```

This is a general obstruction from the binary square adjacency chart, not an optimization over fixed-order grafts. The constructive question is still to find a low-order, low-height strong tournament with the required path-count address.

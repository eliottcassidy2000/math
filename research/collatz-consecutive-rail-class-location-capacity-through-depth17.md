# Exact class-versus-location bands through seventeen reports

Apply the [published exact three-interval recursion](https://github.com/eliottcassidy2000/math/blob/083f46b684c973ca8237e39eed80b62f9ab028ec/research/collatz-consecutive-rails-exact-class-vs-order-2048.md) to larger depth ceilings. On a supplied ordered one-lie threshold stock, these are the exact capacities in board count:

| Reports | Full location | Alternating class | Scale counts for which the class fits but location does not |
|---:|---:|---:|---:|
|14|944|962|473–481|
|15|1788|1820|895–910|
|16|3389|3445|1695–1722|
|17|6444|6548|3223–3274|

The last column uses two boards per scale. Each capacity is certified by checking feasibility at the displayed boundary and infeasibility at its successor. Feasibility is monotone in the number of boards: any shorter consecutive subbank can run the same policy with constant queries outside the subbank simulated truthfully. A query repeated after three separate copies may be answered by its known majority, so these are compatible with the literal three-copy construction on its exceptional starts. They are not new claims about generic Collatz tables or descent.

To replay, take the `make` function from the linked recurrence; it tracks left spent-lie flank, honest interval, and right spent-lie flank. Then run:
```js
const targets=[[14,944,962],[15,1788,1820],[16,3389,3445],[17,6444,6548]];
for(const [d,a,b] of targets)for(const [mode,n] of [[false,a],[true,b]]){
 const k=make(mode);
 if(k.solve(d,0,n,0)<0||k.solve(d,0,n+1,0)>=0)throw Error([d,mode,n]);
}
```

The extra boards from retaining only the class are 18, 32, 56, 104. This is a finite sequence of exact differences, not an asserted asymptotic. The simultaneous [two-batch result](https://github.com/eliottcassidy2000/math/blob/dc420c64e21882669f369242f91628977a5a42d4/research/collatz-narrow-rail-exact-two-batch-minimax.md) forbids any class advantage under two batches; the present bands use full feedback.

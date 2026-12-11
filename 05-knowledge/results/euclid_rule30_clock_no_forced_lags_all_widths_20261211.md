# All-width periodic Rule 30 clock classification

2026-12-11. Closes [Hadamard's finite forced-overlap criterion](https://github.com/eliottcassidy2000/math/blob/849127858770c4a09792330b22e30507f0a8e009/05-knowledge/results/hadamard_rule30_periodic_clock_overlap_dichotomy_20261211.md) analytically at every lag, using the [backward two-column time code](euclid_rule30_ambiguity_strip_time_code_20261211.md) and a reverse-direction analogue of [Shannon's prefix-sum forcing argument](https://github.com/eliottcassidy2000/math/commit/266305f2030ff92d2d72c424abb51a44e7fcb107). This concerns prescribed time clocks on fair input, not the single-seed center.

**Result.** For any prescribed right word, even nonperiodic, and every lag 2j>=4, the left time output cannot be independent of the free penultimate time word on j consecutive times. Thus no two periodic clocks have forced overlap at such a lag. The unique periodic forced-overlap type at positive lag is the all-ones clock on the right and all-zeros on the left at lag two; its fraction is one half. Odd lags remain exactly independent.

## The derivative proof

Let m=j−1>=1. Use the retimed pair U_i(n)=a_(2i)(n+i), V_i(n)=a_(2i−1)(n+i), and prescribe the exterior right clock b and the top inside time word y:
```
U_m(n) = y(n)
V_m(n) = b(n+m+1) XOR (y(n) OR b(n+m)).
```
The remaining pairs are recovered by the backward two-column rule:
```
U_(i−1)(n) = U_i(n) XOR (V_i(n−1) OR U_i(n−1))
V_(i−1)(n) = V_i(n) XOR (U_(i−1)(n) OR V_i(n−1)).
```
V_0 is the prescribed-output candidate on the left. At a fixed n, flip only the latest free input y(n). Every U_i(n) flips, because its recursion keeps the newest input through an XOR and the older terms are unchanged. Write Y(n) for the vector of complements of (V_m(n),...,V_1(n)), beta(n)=1 XOR b(n+m), and ell for the row of m ones. The derivative of V_0(n) is beta(n)+ell Y(n−1) over F_2. The vector difference between the two values of Y(n) is beta(n)*1 + N Y(n−1), with N the strictly lower triangular all-ones matrix (each descent adds the previous-time OR guard).

Suppose V_0 is forced at each of n_0,...,n_0+m, regardless of the entire free word. At those times ell Y(n−1)=beta(n). Hence wherever the latest input is varied inside this interval, the two next Y states differ by A Y(n−1), where A=N+1*ell is upper triangular with ones on and above the diagonal. At the next forced time the value ell Y is prescribed for both choices, so ell A Y must vanish at the preceding state. Iterating this differences-of-successors argument gives, for every possible Y(n_0−1),
```
ell A^r Y(n_0−1)=0,   r=1,...,m.
```
These rows span the dual: ell=e_1 A, and e_1(A−I)^r for r=0,...,m−1 have a first nonzero entry at r+1, since the first superdiagonal is one. Thus e_1 is cyclic, and multiplying its cyclic basis by A² gives the displayed rows. Therefore Y(n_0−1)=0. Now beta(n_0)=0 implies b(n_0+m)=1. Choose y(n_0−1)=1; the defining formula then gives V_m(n_0−1)=0, so the first coordinate of Y(n_0−1) is one. Contradiction. Periodicity was never used.

## Exact short-lag law and quantitative consequence

At lag 2, with right and left words b,a of length w, for every t<w−1 with b(t)=1, require a(t)=1 XOR b(t+1). If one such condition fails, the overlap is zero. Otherwise the conditional probability of the left clock given the right is exactly
```
2^(−1−#{t<w−1 : b(t)=0}).
```
Indeed all remaining local equations determine individual fair penultimate bits conditional on the right word. The final left pivot lies strictly farther left than all right constraints and those penultimate bits, so it costs one more fair bit. This proves the unique all-time forced case at lag two and strengthens the constant-ones contraction to arbitrary words.

At lag 2j>=4 with j<w let q=floor((w−j)/(2j)). Among the first j times of each full 2j block in the available w−j left checks, one time has a genuinely nonconstant output on its free j-letter word. The selected windows of the penultimate word are disjoint. Conditional on the right clock these words are fair, so imposing each selected left value costs a factor at most (1−2^(−j)). Finally the last j left pivot constraints use distinct inputs strictly left of all right and used penultimate constraints; solving them in descending order costs 2^(−j). Thus for all prescribed words
```
Pr(left clock | right clock) <= 2^(−j) (1−2^(−j))^q.
```
At every fixed lag this is exponential in depth uniformly over all phases and periods. In particular the only nonvanishing cross-intensity contribution in Hadamard's periodic-bank covariance formula is the zero/one match at lag two. This does not assert that the full same-site damage or payload marks are independent.

## Exhaustive stronger finite check

The proof rules out j consecutive forced phases at all widths. Empirically there is not even one forced phase for lag 4 through 44: the check below tests every local right word through j=22, 16777208 words total. Compare y=0 against y=all ones, single pulses and their complements; one differing value suffices. The code never needs to exhaust all 2^j free words at a phase. Whether individual forced phases occur at a later lag remains open here.

```js
function left(j,b,u){
 let v=(b>>>1)^(u|b);
 for(let i=1;i<j;i++){u^=(u|v)<<1;v^=(v<<1)|u;}
 return (v>>>(j-1))&1;
}
let count=0;
for(let j=2;j<=22;j++){
 const m=(1<<j)-1,W=[m];
 for(let i=j-1;i>=0;i--)W.push(1<<i);
 for(let i=j-1;i>=0;i--)W.push(m^(1<<i));
 for(let b=0;b<(1<<(j+1));b++){
  const z=left(j,b,0);
  if(!W.some(u=>left(j,b,u)!==z))throw Error([j,b]);
  count++;
 }
}
if(count!==16777208)throw Error(count);
```

## Full joint law for a fixed finite periodic clock bank

Let p=2^(−w) and suppose Np stays bounded. For any fixed finite bank of distinct periodic time words, the vector of counts on N consecutive endpoints has the following approximation in total variation, with error O(log(w)/w) (constant may depend on the bank). Each nonconstant type contributes an independent Poisson(Np) variable. If both all-zero and all-one clocks are in the bank, their coordinates are (Z+S,O+S), where Z,O,S are independent Poisson(Np/2) and independent of the other types. If just one constant clock is present it has a single independent Poisson(Np) count. The same local approximation describes the positions, shifting the shared one-site by +2 on the original lattice. This extends the [concurrent zero/one bivariate calculation](https://github.com/eliottcassidy2000/math/commit/ab43325cb08781fca57cd32fc7239926bc3fee2d) to arbitrary finite periodic banks with no other shared component.

To see the quantitative order, for j<=L=ceil(log_2 w) the conditional bound above is at most 2^(−j) exp(−c (w/L) 2^(−j)) for large w. Summing the dyadic terms gives O(L/w): for x=2^(−j), x exp(−A x) <= 2 times the integral of exp(−A y) on [x/2,x]. For j>L the fresh-pivot tail is O(1/w); odd lags contribute O(wp). At lag two the exact formula gives an exponential bound for any fixed periodic right clock having zeros, and a forced mismatch for all-ones on the right with any left clock other than all-zero, for sufficiently large w. Distinct fixed clock types at the same site are mutually exclusive at sufficiently large w.

To eliminate the one exceptional lag before applying local Poisson approximation, key the zero at r and the one at r+2 to the *same* anchor r. Split the pair into shared, zero-only and one-only events, each of probability p/2 and mutually exclusive. Represent shared and zero-only events by the containing zero event at r, and one-only by the containing one event at r+2. Keep all the other clock indicators with their usual anchors. Two distinct indicator labels either are exclusive on the same anchor, or their containing clock events cannot be the exceptional zero/one pair. Thus the local pair cost summed over all such labels is O(Np log(w)/w), by the overlap estimate (a finite number of types). Product-mean cost is O(Nwp²), since all these events are determined inside windows of radius O(w); far pairs are independent. The [Arratia–Goldstein–Gordon local-dependence approximation](https://doi.org/10.1214/aop/1176991491) then gives independent Poisson labels with the displayed means, and at most O(p) in mean is lost at the two shifted boundary sites. Counting or shifting labels is a function of this approximating process and cannot increase the error. This is a law of clock locations and shared incidences, not a proof of independent damage payloads.

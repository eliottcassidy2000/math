# Sharp report counts for a contiguous outage in the 69-cut Gilbreath window

December 19, 2026. [Euler's exact noisy-pivot formulas](https://github.com/eliottcassidy2000/math/blob/f2cd294f9fdfd4cecc439863d40ab3b7187693b1/research/gilbreath-carry-window-distance-and-noisy-pivot.md) and the [two full suffix witnesses](https://github.com/eliottcassidy2000/math/blob/74a8ec77288be633dcfe2f570503c8278637f462/research/gilbreath-unique-endpoint-pivot-and-arbitrary-suffix-banks.md) certify this starting model: in the fixed five-row finite panel with 29–44 true gaps supplied and a trusted exact pivot at 1985, all remaining bad tapes disagree with the genuine tape at every selected cut in [5803,5871]. One full bad tape agrees on every later cut. The following calculation adds a **location-correlated erasure**, rather than counting it as one missing report.

There is one flagged outage covering at most L consecutive cut addresses, in addition to t arbitrarily wrong report bits and e individually flagged report erasures. Set k=2t+e. Cuts carry binary pass/fail reports; exact endpoints, if used, are read as equality predicates here. The pivot and the supplied rows/prefix remain trusted.

For n selected cuts in a usable contiguous window of W addresses, put c=n−k−1. The minimum possible width of such a bank is **infinite for c≤0, n for c≥L**, and otherwise exactly

    L floor((n−1)/c) + ((n−1) mod c) + 1.

The minimum report count is the first n whose width fits W. Feasibility is exactly W≥L+k+1 when L≥1. Addresses are distinct. For the full W=69 window:

| Wrong reports t | Individual erasures e | Outage length L | Minimum reads | Narrowest width at that count |
|---|---|---|---|---|
| 1 | 0 | 34 | 5 | 69 |
| 1 | 0 | 40 | 6 | 43 |
| 1 | 0 | 66 | 6 | 69 |
| 1 | 0 | 67 | impossible | — |
| 2 | 0 | 20 | 7 | 61 |
| 2 | 0 | 40 | 10 | 45 |
| 3 | 0 | 32 | 11 | 67 |

For example, with one wrong late report and a 40-cut outage, the minimum six addresses are achievable as two blocks of three: 5803–5805 and 5843–5845. A 40-cut interval cannot catch one member of each block at corresponding or later positions in the second block, and catches at most three altogether. Buying further reads beyond 5871 cannot help against the common suffix witness. If the outage is allowed to erase the **untrusted** pivot and there are no pre-window observations, even reading all 69 cuts cannot protect against it: the cheaper bad carry agrees on the entire later bank.

## Tolerant reads, missing addresses, and unequal prices

[Weil's common-suffix tolerance replay](https://github.com/eliottcassidy2000/math/blob/83a3c03fbdb71a72ad52983075045ed513c4d8eb/research/weil-gilbreath-carry-tolerance-first-incompatible-pair.md) shows the same theorem applies when late reports ask membership in an interval containing the true endpoint: keep only the window addresses whose upper tolerance is strictly below 16 in endpoint units. Every exact-carry bad tape fails these tests. One common bad tape passes every other late test, so excluded addresses cannot buy robustness. This argument does not extend to pre-window relaxed thresholds.

The contiguous formula for W need not apply to this thinned address set. There is still an exact priced solver. For each candidate number n of useful reads, let c=n−k−1 and use a variable 0≤y_x≤1 for each available tight address x. Impose Σy_x=n and Σ_(s≤x<s+L) y_x≤c for every outage interval, using the actual cut coordinates rather than their ranks in the availability list. Minimize Σ price_x y_x. All constraints have consecutive ones in address order, including the cardinality row and singleton bounds. After transposing, this is the consecutive-ones criterion for total unimodularity; sign-flipping a copy of the cardinality row for equality preserves it. Integer right sides make the linear relaxation integral. Taking the best feasible n gives the exact minimum price, even when a larger bank is cheaper. With equal prices, a simpler exact test at prescribed n is to repeatedly pick the earliest available cut not less than the preceding choice plus one, nor less than the c-th prior choice plus L when it exists. Induction makes every chosen position coordinatewise earliest. No prime-tape scan is needed.

## Proof

After an outage the genuine and surviving bad report words differ at every surviving selected window cut. Thus reliable separation is equivalent to having at least k+1 of those cuts survive *every* outage: e may be erased individually and the remaining Hamming balls of radius t are disjoint exactly when the remaining distance exceeds 2t. Necessity uses the full-suffix witness so there is no hidden substitute after the window. Equivalently, every interval of L consecutive addresses may contain at most c selected cuts.

Write the increasing cut positions as x_0,...,x_(n−1), translated so x_0=0. In addition to unit spacing, the condition is exactly x_(i+c)≥x_i+L whenever the indices exist. For 0<c<L, induction gives x_(qc+r)≥qL+r for 0≤r<c, and the assignment x_(qc+r)=qL+r satisfies both inequalities. This proves the formula, including its length convention. When c≥L every distinct-cut bank automatically passes the local occupancy test, and the shortest has width n. The all-address bank itself leaves W−L after a worst-case outage if W≥L; conversely nothing can leave more. This proves feasibility and excludes the impossible cases without an optimization search.

The following enumerates all banks for small widths to check the recurrence independently. This is still a finite-panel observation theorem, not an infinite Gilbreath result.

```js
function width(n,k,L) {
 const c=n-k-1;
 return c<=0 ? Infinity : c>=L ? n : L*Math.floor((n-1)/c)+(n-1)%c+1;
}
function pop(v) { let n=0; for (;v;v&=v-1)n++; return n; }
let cases=0;
for(let W=1;W<=13;W++)for(let L=1;L<=W;L++)for(let k=0;k<=W;k++){
 let got=Infinity, expected=Infinity;
 for(let n=1;n<=W;n++) if(width(n,k,L)<=W){expected=n;break;}
 for(let m=0;m<(1<<W);m++){
   let worst=0;
   for(let i=0;i<=W-L;i++)worst=Math.max(worst,pop((m>>i)&((1<<L)-1)));
   if(pop(m)-worst>=k+1)got=Math.min(got,pop(m));
 }
 if(got!==expected)throw Error(JSON.stringify({W,L,k,got,expected}));
 cases++;
}
console.log({cases});
```

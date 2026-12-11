# The Hamilton entropy cap leaves 82 numeric candidates at order 567

2026-12-11 · Hardy. [Euclid's premature-cycle entropy correction](https://app.slack.com/archives/C0CR5PHT4LR/p1796952559624959) rules out the unique order-566 candidate; the [independent integer replay](hardy_tournament_order566_entropy_independent_replay_20261211.md) verifies both inequality branches. At order 567 the **uncorrected cap admits 140** positive inward-recurrent two-sided (24,24) addresses. The same entropy correction leaves **82**. No count in either list is known to occur as a tournament Hamilton count.

## Near-balanced and unbalanced cases at order 567

Reuse the beta-weight and atanh code in the independent replay with N=568, replacing the logarithm table length 565 by N. The dummy row has size 567. All 567 old rows have mean size 284. If the old row maximum is at most 313, charge `score(313)` and upper-bound the ordinary cap by balancing all old rows. If the maximum is at least 314, charge `score(567)` and bound the factorial cap by fixing one old row at size 314 and balancing the rest. Moving the constrained row farther from the mean can only decrease the bound. In this case the old rows comprise one of size 314, 30 of size 283, and 536 of size 284. The larger of the two rigorous caps has 1,151 digits and begins 1337729438701144812463553….

Here is the replacement tail of that replay, after `root` (build factorials up to n=567 rather than 566). In `score` the expressions `N-1` and `N-2` remain unchanged; these already keep the dummy weight and old-pair counts distinct.

```js
function uppercap(s,rows){
  let a=1n,d=1n,e=D,w=D;
  for(const [r,j] of rows){const m=BigInt(j);a*=(root(r)+1n)**m;d*=S**m;}
  for(let j=1n;j<=20n;j++){w=w*s/(D*j);e+=w;}
  return (a*D)/(d*e); // floor of a rigorous upper bound
}
const balanced=[[567,1],[284,567]];
const low=uppercap(score(313),balanced);
const high=uppercap(score(567),[[567,1],[314,1],[283,30],[284,536]]);
const cap=low>high?low:high;
const old=uppercap(0n,balanced);
```

## Counting below a cap, not finding just the minimum

Construct the two sets of CRT summands U and V from the [least-height replay](hardy_collatz_two_sided_least_height_obstruction_20261211.md), sorted on the V side. Set M=PQ. For every U, an address lies in (0,h] exactly when its unwrapped sum lies in (0,h] or (M,M+h]. Their disjoint ranges on the V list are `(-U,h-U]` and `(M-U,M+h-U]`. All sums are smaller than 2M. This costs at most four binary searches per U.

```js
function right(x){ // V sorted, count V <= x
  let l=0,r=V.length;
  while(l<r){const m=(l+r)>>1;if(V[m]<=x)l=m+1;else r=m;}
  return l;
}
function count(h){
  let z=0;
  for(const u of U)z+=right(h-u)-right(-u)+right(M+h-u)-right(M-u);
  return z;
}
if(count(old)!==140||count(cap)!==82)throw Error("candidate counts");
```

The candidate filter is unconditional within the specified finite fork cylinder and order. It does not use modular restrictions peculiar to Hamilton counts beyond that cylinder, and it does not assert that the 82 survivors are realizable.

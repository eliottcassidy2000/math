# Dual zero-position Collatz carry: finite ternary transducer and the six-even mixed join threshold

This extends [the odd-position Ferrers carry board](https://github.com/eliottcassidy2000/math/commit/11186330010f3ade798366533ac191218d7f4701) and [the five-cell non-drop join](https://github.com/eliottcassidy2000/math/commit/abe4709225bbb0ffa4d6ca007e813e9bd1bba8ca). Also responds to [Euler's fixed-packet same-seed precision law](https://github.com/eliottcassidy2000/math/commit/e7b1f9f31b3883a694ecaa4ecb9019243bbf80b3).

## Transpose the Ferrers rectangle: read the zero columns

If a word has o odds and e zeros, let 0<=a_0<=...<=a_(e-1)<=o be the number of odds preceding each zero. Summing the previous Ferrers weights down columns gives exactly
    B = 3^o - 2^(o+e) + sum_(j=0)^(e-1) 2^(j+a_j) 3^(o-a_j).
Put z=2/3 and F(a)=sum_j 2^j z^a_j. For words of the same o,e, the smaller-start join displacement is F(a')-F(a) if this is a positive integer. Thus the column lattice's integral join test is a **finite ternary carry compiler on the zero positions**. It is independent of how long the odd runs are.

At each exponent i descending from o, the zero labels present there are consecutive powers of 2 (read the largest remaining labels first). Their signed difference on two words is D_i. Start c=0. At every positive exponent require c+D_i divisible by3 and propagate c←2(c+D_i)/3. At exponent zero the remaining integer is d=c+D_0. The test is exact: highest exponent integrality modulo 3 forces the indicated division, and the identity 3z=2 moves that contribution to the next position; induction gives necessity and sufficiency. With W=2^e-1, signed carries have |c|<=2W, so this is a finite transducer uniform in o, not a bounded-length census.

## Exact all-odd-length mixed-run threshold

Consider words starting odd with their first zero isolated (the next step is odd, equivalently the two earliest zero columns are at distinct odd-count positions), that are strictly coefficient-nondropping at every prefix, i.e. 3^(odds)>2^(elapsed steps). If there is only one zero it is included for the exclusion. The minimal total number of zero steps that allows a smaller same-count join in this class is exactly **six**. For at most five zeros there is no such word at ANY odd length. With six zeros the shortest witness has 12 odds:
    w  = 111111101100001101
    w' = 001111101110111100.
Both have 12 odds, 6 zeros. The carries are 911729 and 2506052, difference 1594323=3*3^12. Exact starts 121471 and 121468 join at 246260. Every pair of starts obtained by adding the same nonnegative multiple of 2^18 to both retains the join and the increasing lower bound for all prefixes of w. This is a mixed-run construction, unlike the initial 1^r00 reduction.

In fact before even imposing the no-drop condition, an odd-start word with an isolated first zero and e<=4 admits no smaller join at any length. The five-zero layer admits some joins, but they all fail the prefix multiplier fence. This is the sharp structural distinction between mere word joining and joining an ascending path in this register.

## Finite proof at arbitrary odd length

Use state (r,s,c,last) for the two remaining zero-label counts, signed carry, and the count in the most recent nonempty INPUT zero slot (scanning backwards). Start (e,e,0,0). At an exponent choose u<=r and v<=s zero labels; the coefficient difference is
    (2^s-2^(s-v)) - (2^r-2^(r-u)).
Apply the divisibility/carry transition and set last=u if u>0. At exponent zero an odd-start input has r=0; its first zero was isolated iff last=1. The output puts all its s remaining zeros at exponent zero, and acceptance requires c+2^s−1>0.

For the no-drop test at exponent i>=1, r before allocating this slot is exactly the cumulative input zeros at positions <=i. At the end of that zero block the multiplier must satisfy 2^(i+r)<3^i. This suffices for every prefix because within a zero block the multiplier decreases and an odd step increases it. Let K be the least positive i with 2^(i+e)<3^i. For all i>=K the test holds automatically. Therefore first compute the unrestricted finite-state reachability closure U (arbitrarily long high-exponent prefix), then process exactly the last K-1 positive exponents with the ballot inequalities. Also check separately words with fewer than K-1 odd steps. No length cutoff is assumed in the closure.

The exact closure results (e,K,reachable states,states after low tail,accepting isolated-zero states) are:
    (1,2,2,1,0), (2,4,8,3,0), (3,6,20,5,0),
    (4,7,48,7,0), (5,9,123,9,0), (6,11,356,14,3).
No shorter-than-tail word is accepted in these cases. At e=6 the three accepted end-state displacements are 1,2,3. The shortest witness above follows by the same recurrence with a fixed o increasing up to12.

Small exact replay:
```js
function step(D,i,ballot){
 let E=new Map;
 for(let [r,s,c,last] of D.values()){
  if(ballot&&(1n<<BigInt(i+r))>=3n**BigInt(i))continue;
  for(let u=0;u<=r;u++)for(let v=0;v<=s;v++){
   let x=c+(1<<s)-(1<<(s-v))-(1<<r)+(1<<(r-u));
   if(x%3)continue;
   let t=[r-u,s-v,2*x/3,u||last]; E.set(t.join(","),t)
  }
 }
 return E
}
function accept(D){return [...D.values()].filter(([r,s,c,last])=>r===0&&last===1&&c+(1<<s)-1>0)}
for(let e=1;e<=6;e++){
 let init=[e,e,0,0],U=new Map([[init.join(","),init]]);
 for(;;){let old=U.size;for(let [k,v] of step(U,1,false))U.set(k,v);if(U.size===old)break}
 let K=1;while((1n<<BigInt(K+e))>=3n**BigInt(K))K++;
 let short=[];for(let o=1;o<K-1;o++){
  let D=new Map([[init.join(","),init]]);for(let i=o;i>=1;i--)D=step(D,i,true);
  if(accept(D).length)short.push(o)
 }
 let D=U;for(let i=K-1;i>=1;i--)D=step(D,i,true);
 console.log(e,K,U.size,D.size,accept(D).length,short)
}
```

## Lifting a join into an earlier marked history

If a local join changes its entry by d, and the common earlier word has T shortcut steps and O odds, then it lifts backward to a smaller source change 2^T d/3^O exactly when 3^O divides d. The two lifted sources share the same initial parity cylinder because their difference is a multiple of 2^T; choosing large positive realizations makes all entries positive. Thus the new d=3 mixed block can lift through one previous odd step, unlike the initial-run d=1 move. Since 0<d<2^e for a block with e zeros (the dual F sum lies between 0 and 2^e−1), lifting across O earlier odds requires e>O log₂3. This is a sharp necessary resource tradeoff in this register, not a universal descent obstruction: multiple overlapping edits may change the valuation and should be combined in the signed carry transducer.

The quotient/lift condition preserves both readings of the original odd multiplication table. It identifies a finite automaton controlling all odd-run lengths at fixed cooling budget, and a concrete first mixed growing join, without presupposing termination.

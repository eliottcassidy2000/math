# Exact one-lie ordered Collatz budgets at five and sixteen scales

The [factored threshold construction](https://github.com/eliottcassidy2000/math/blob/4b797375db04d99178d9c743646e6e7c72885af1/research/collatz-consecutive-merger-rail-factored-threshold-locators.md) realizes at least three distinct parity cells per threshold on infinitely many starts on either consecutive merger rail, in a square of side O_G(sqrt(m)). The [ordered-rail theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/c31bc8eef4fe804414de87fed9c5663a17f4f95d/concepts/cut-codes/collatz-consecutive-rails-logarithmic-once-only-location.md) gives the logarithmic asymptotic and exact G=3 example. The finite minimax computation below gives **seven adaptive reads for five scales (27 fixed), and nine for sixteen (93 fixed)**. These are class decisions, not recovery of the whole hidden board.

## Exact recursion

The 2G candidate moduli are sorted and the two answer classes alternate. For fixed G, every parity cell in a square of side O_G(sqrt(m)) is constant or a single threshold once m is large: the product is O_G(m) and its quotient across all moduli changes by at most one. The lower bound grants comparisons against every cut, even with logical repeats.

Keep disjoint sets A,B of boards compatible with zero and one false replies. For received side S, the new state is A∩S and (B∩S)∪(A outside S). A terminal state uses at most one class. The finite recursion checks both replies and seeks the first feasible depth; a query with a branch leaving the state unchanged cannot reduce that depth. The replay verifies that the winning trees use each cut at most three times on every path. Thus the factored construction supplies distinct cells without a reread. The fixed result is three copies at every adjacent cut: the opposite-class adjacent pair can be separated only at that cut; asking three copies of each cut suffices.

## A sharper transcript bound

Along a classifying transcript two possible same-class boards require at least two separating comparison occurrences. With at most one comparison occurrence between them, an intervening opposite-class board has the answer word of one endpoint, and so would remain possible. Any two possible boards disagree on at most two queried comparisons, by the one-lie budget. Three same-class boards in one transcript would require at least four separating comparisons between the extremes, impossible. Also, if one board matches *honestly*, a second board cannot share its transcript, since they'd disagree on at most one comparison.

Pad an abstract depth-d tree to length d. The 2G honest transcripts require singleton slots; the 2G·d exactly-one-lie scenarios use slots of capacity two. Hence **2^d ≥ G(d+2)**, strengthening the unrefined packing bound. The finite replay gives a tighter lower bound at sixteen scales.

The density-one [parity locator obstruction](https://github.com/eliottcassidy2000/math/blob/6a8d4e1838377047736a7074c271551ee0019d7c/research/collatz-consecutive-mergers-precision-locator-threshold.md) still applies: these parity cells occur on special subsequences. This is not a Collatz descent argument.

## Exact replay (Node.js)
```js
function solve(G){
 const n=2*G,F=(1n<<BigInt(n))-1n;
 const L=Array.from({length:n-1},(_,i)=>(1n<<BigInt(i+1))-1n);
 let ev=0n;for(let i=0;i<n;i+=2)ev|=1n<<BigInt(i);const od=F^ev;
 const memo=new Map, moves=new Map;
 const terminal=(A,B)=>!((A|B)&ev)||!((A|B)&od);
 function key(A,B,d){return [A,B,d].join()}
 function good(A,B,d){
  if(terminal(A,B))return true;
  if(!d)return false;
  const k=key(A,B,d);if(memo.has(k))return memo.get(k);
  for(let i=0;i<L.length;i++){
   const l=L[i],r=F^l,a=A&l,b=(B&l)|(A&r),c=A&r,e=(B&r)|(A&l);
   if((a===A&&b===B)||(c===A&&e===B))continue;
   if(good(a,b,d-1)&&good(c,e,d-1)){memo.set(k,true);moves.set(k,i);return true}
  }
  memo.set(k,false);return false;
 }
 let d=0;while(!good(F,0n,d))d++;
 const count=Array(L.length).fill(0);
 function replay(A,B,d){
  if(terminal(A,B))return;
  const i=moves.get(key(A,B,d));if(++count[i]>3)throw Error("excess copies");
  const l=L[i],r=F^l;
  replay(A&l,(B&l)|(A&r),d-1);replay(A&r,(B&r)|(A&l),d-1);
  count[i]--;
 }
 replay(F,0n,d);return d;
}
for(const [g,d] of [[1,3],[2,5],[3,6],[4,7],[5,7],[6,7],[7,8],[8,8],[9,8],[10,8],[12,9],[16,9]])
 if(solve(g)!==d)throw Error("budget mismatch");
console.log("verified");
```

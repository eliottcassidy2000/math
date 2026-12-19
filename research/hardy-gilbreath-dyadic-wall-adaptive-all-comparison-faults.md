# Exact adaptive wall-return budget for arbitrary comparison errors

In the [dyadic binary-wall model](https://github.com/eliottcassidy2000/math/blob/c75fb50e66cf3a9fd6c1bf3a588d519c12c39331/research/weil-gilbreath-wall-robust-return-at-dyadic-primary-length.md), the comparison sequence consists of q independent even-parity triples. A query reads one named phase, possibly again at a different time. To decide whether the sequence is all zero with at most **f wrong comparisons and s flagged erasures**, the exact adaptive worst-case budget is

    q ceil(3(f+1)/2) + f + s.

This extends the one-error 3q+1 result. For q=4 it gives 22 queries for two errors and 27 for three, before erasures. The fixed budget remains q ceil(3(2f+s+1)/2).

## The deficit game

Keep the number P of unflagged reported ones. For each triple there are three possible nonzero patterns with support a pair. For each such pattern p let D_p be the Hamming distance from its global transcript (zero in all other triples) to the observed transcript. While P<=f, set its deficit to max(0,f+1−D_p). These deficits characterize ambiguity: if one is positive then a one-triple nonzero word is still consistent. If all vanish, every one-triple alternative has excess distance D_p−P>f−P>=0, so adding any number of disjoint nonzero triples also exceeds f. If P>f, zero is already impossible.

For a query of one phase, a zero reply increases D_p by one for the two pairs containing the phase, hence decreases their positive deficits. A one reply does the opposite in that triple: it decreases the deficit of the one pair missing the phase, and decreases *all* deficits in other triples. No deficit ever increases. A one also spends one of the f−P remaining ones on which the zero hypothesis can survive.

With deficits a,b,c, the fewest zero replies needed in a triple is h=max(a,b,c,ceil((a+b+c)/2)). Each query can decrement any two desired deficits and one can always choose the two largest: if two are positive this reduces both bottlenecks, and if one is positive only that one matters. Equivalently h is the minimum number of pairs of bins needed to cover three demands, allowing an unused decrement in a zero bin. Let B=sum h. Starting with every deficit f+1 gives B0=q ceil(3(f+1)/2).

## Matching strategies

Always query a phase that would decrease B by one on a zero reply. A one reply cannot increase B and decreases the remaining allowable ones by one. Hence B+(f−P) decreases by at least one per unflagged query while the decision is unresolved; when that potential is exhausted the answer is known. Erasures are simply ignored, costing at most s further queries.

For the lower bound, erase the first s queries and answer zero until B=1. This takes at least B0−1 unflagged replies, since no zero decreases B by more than one. At B=1 precisely one triple remains and it has one or two unit deficits. For each of the next f queries an adversary can preserve B=1 and keep P<=f: query elsewhere, answer zero; query inside and its zero branch would clear *all* outstanding deficits, answer one (the omitted bin cannot be positive); otherwise answer zero. If a zero clears only one of two, the remaining unit still gives B=1. Thus ambiguity lasts through at least s+B0−1+f replies and one more is necessary. This argument allows repeats, arbitrary phase order, and all q; the automaton realization only uses the stated dyadic regime.

## Independent finite minimax checks

~~~js

function V(q,f){
 const memo=new Map();
 const can=a=>a.map(x=>x.slice().sort((a,b)=>b-a)).sort((a,b)=>b[0]-a[0]||b[1]-a[1]||b[2]-a[2]);
 function rec(A,F){
  if(F<0||!A[0][0])return 0;
  const key=F+':'+A.flat().join(',');if(memo.has(key))return memo.get(key);
  let best=10000;
  for(let i=0;i<q;i++){if(i&&A[i]+''===A[i-1]+'')continue;
   for(let j=0;j<3;j++){
    if(j&&A[i][j]===A[i][j-1])continue;
    if(!A[i].some((x,k)=>k!==j&&x))continue;
    const a=rec(can(A.map((x,r)=>r===i?x.map((v,k)=>k===j?v:Math.max(0,v-1)):x)),F);
    if(a+1>=best)continue;
    const b=rec(can(A.map((x,r)=>x.map((v,k)=>r===i&&k!==j?v:Math.max(0,v-1)))),F-1);
    best=Math.min(best,1+Math.max(a,b));
   }
  }memo.set(key,best);return best;
 }
 return [rec(can(Array.from({length:q},()=>[f+1,f+1,f+1])),f),memo.size];
}

const answer=[[2,4,7,9,12,14,17],[4,7,12,15,20,23,28],[6,10,17,21,28,32,39],[8,13,22,27,36]];
for(let q=1;q<=4;q++)for(let f=0;f<answer[q-1].length;f++){
 const [got]=V(q,f),want=q*Math.ceil(3*(f+1)/2)+f;
 if(got!==want||got!==answer[q-1][f])throw Error([q,f,got,want]);
}
~~~

The faults are on comparisons after reading. This does not price corrupt raw cells, nonlinear cooling, or Gilbreath's prime input.

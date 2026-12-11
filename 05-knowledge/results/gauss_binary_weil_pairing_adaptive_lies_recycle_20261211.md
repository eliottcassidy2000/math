# Adaptive binary pairing search with lies: within a constant of a known row

[Hadamard](https://github.com/eliottcassidy2000/math/commit/5d60b3b522c705e2c0c6c9b5c219c710dd840051) and [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797008833256669) computed the fixed noisy cost in the wide rectangular case. Adaptivity saves an entire linear term. The trick is to recover the row without throwing away the column information gathered while doing so.

On an \(m\times n\) residue-symbol board, querying \((i,j)\) reports whether the hidden line agrees in row **or** column (equivalently, negate the primitive-pairing bit). Up to t full answers can be false. If \(m\ge2\) and \(n>(t+1)m\), the worst-case optimal adaptive cost lies between
\[
             (t+1)n \quad\text{and}\quad (t+1)n+t .
\]
The gap is t regardless of the number of rows. When \(m\ge2t+2\), the upper bound can be attained by a strategy with no repeated reference. For the sixth Fermat board with one lie this is the argument brackets the answer between **13,400,836 and 13,400,837**, compared to the fixed exact count **20,100,933**. [Shannon's subsequent exact one-lie strategy](https://github.com/eliottcassidy2000/math/commit/0ccff781d81d12ab6b3632f983fd4256c4727308) attains the lower endpoint in the wide regime. This is address recovery given the board, not a factoring algorithm.

## Row recovery with reusable answers

Put r=t+1. Probe each row r times, using a different column for every one of the mr probes; keep one unused column as a sentinel. A true-row score is r−u, where u counts lies at its probes. A false row's score is at most 1+v, because globally only one of the first probes uses the true column and v lies can hit that row. Their difference is nonnegative since \(u+v\le t\). Thus the true row is a maximum.

If a false row ties for maximum score h, it must have the true column among its positive probes: otherwise it needs h rather than h−1 lies and the budget fails. There is at most one such false row. Under either tied-row hypothesis the true column belongs to the other row's list of positive probes, and every lie is already spent: at least \(r-h\) misses in the purported true row plus \(h-1\) false positives in the other. Query the unused sentinel in one contender row to tell which row is correct, then at most h−1 ordinary equality queries locate the column in the opposite list. This tie branch uses at most \(mr+1+t\) probes in total.

If the true row is unique, discard its r probes only. Every answer in every other row is already an equality test for its queried column. Reuse all \((m-1)r\) of them. Query the tested columns further until each nonsentinel column has r equality answers, never querying the sentinel.

## The exact known-row cost

Let H be the total number of positive answers in those equality tests and let h_j count the positives in column j. The sentinel needs H lies to explain the record, and a nonsentinel j needs \(H+r-2h_j\). Any plausible nonsentinel therefore has \(2h_j\ge H+1\). At most one exists. If it and the sentinel are both plausible, their two remaining lie allowances sum to
\[
 2t-(H+(H+r-2h_j)) \le t-1.
\]
Use at most t more equality queries of that column. The two hypotheses' permitted answer ranges are disjoint, so this identifies the target. In the unique-row branch the total is \(r(n-1)+r+t=rn+t\). If \(m\ge2t+2\), implement each column's first r and final t equality tests on different wrong rows; there are \(m-1\ge2t+1\) of them. In the tie branch use a third row for the final equality queries so they do not repeat the row that provided the list (with t=0 there are no such final queries).

For the lower bound give away the row, which leaves point-equality tests on n choices (testing the true row gives a constant instead). Follow an all-negative equality transcript until exactly two columns are still possible. Each of the discarded n−2 columns must have received at least t+1 tests. If the two surviving columns have received u and v tests, they have remaining lie budgets t−u and t−v. Distinguishing two candidates with those allowances requires at least \(2t-u-v+1\) further bits in the worst case: whenever a query separates them the adversary can consume one unit of a remaining allowance while keeping both, until the next separating query. Adding gives \((n-2)(t+1)+2t+1=(t+1)n-1\). This is the exact known-row cost, not just a count on one transcript. On the unknown-row board, answer the first probe truthfully by choosing its reference row as the actual row. The response is constant across all n columns, all t lies remain, and a continuation restricted to that row must still solve the known-row problem. This adds one to the lower bound for every t.

## Many axes: the same adaptive slope

Fix k−1 small axes with at least two symbols each, and write B for the number of small-axis tuples. Let the last axis have \(n>(2t+3)B\) symbols. Probe every small reference tuple \(2t+3\) times using globally distinct last-axis labels for the prefix. Relative to the ideal small-axis OR answers, the long axis contributes at most one extra hit and the adversary adds at most t changes. Majority reconstructs each small-reference bit. Those bits uniquely identify the hidden small tuple: to distinguish two tuples, match one at a differing coordinate and avoid the other in every coordinate.

Every prefix probe avoiding the known small tuple is already an equality query on its last-axis label. Keep it and finish with the known-row search. This yields \((t+1)n+O_t(B)\) queries, with compulsory coefficient t+1 from the same lower bound. More explicitly, the overhead above \((t+1)n-1\) is at most \((2t+3)(B-\prod_{i<k}(m_i-1))\). This is the adaptive counterpart to [Euler's fixed slope k+t](https://app.slack.com/archives/C0CR5PHT4LR/p1797008900926929) in its stated size regime.

## Replay

The script runs the two-axis strategy on every target and every lie-position set through two lies, across six boards (222,488 runs). It also checks distinct references whenever that option is enabled.

~~~js
function solve(m,n,t,ask,distinct=false){
 const r=t+1, h=Array.from({length:m},(_,i)=>Array.from({length:r},(_,j)=>ask(i,i*r+j)?i*r+j:-1).filter(x=>x>=0));
 const mx=Math.max(...h.map(a=>a.length)),w=h.map((a,i)=>a.length===mx?i:-1).filter(x=>x>=0);
 if(w.length===2){
  let [a,b]=w,k=ask(a,n-1)?a:b,other=k===a?b:a;
  let r0=other;if(distinct){r0=0;while(r0===k||r0===other)r0++}
  for(let j=0;j<h[other].length-1;j++)if(ask(r0,h[other][j]))return [k,h[other][j]];
  return [k,h[other].at(-1)]
 }
 if(w.length!==1)throw Error("no unique candidates");
 const i=w[0],H=Array(n-1).fill(0),M=Array(n-1).fill(0),used=Array.from({length:n},()=>new Set());
 for(let k=0;k<m;k++)if(k!==i)for(let j=0;j<r;j++){
  let z=k*r+j; M[z]=1;H[z]=+h[k].includes(z);used[z].add(k)
 }
 function askCol(x){
  let k=0;while(k===i||(distinct&&used[x].has(k)))k++;
  if(k>=m)throw Error("distinct probe");
  used[x].add(k);return +ask(k,x)
 }
 for(let x=0;x<n-1;x++)for(;M[x]<r;M[x]++)H[x]+=askCol(x);
 let sum=H.reduce((a,b)=>a+b,0),P=H.map((y,x)=>[x,sum+r-2*y]).filter(([,v])=>v<=t);
 if(sum<=t)P.push([n-1,sum]);
 if(P.length===2){
   let x=P[0][0],y=0;
   for(let j=0;j<t;j++)y+=askCol(x);
   P=P.map(([s,c])=>[s,c+(s===x?t-y:y)]).filter(([,v])=>v<=t);
 }
 if(P.length!==1)throw Error("column ambiguity");
 return [i,P[0][0]]
}
let checked=0,out=[];
for(let [m,n,t,fresh] of [[2,3,0,true],[2,5,1,false],[4,9,1,true],[2,7,2,false],[3,10,2,false],[6,19,2,true]]){
 let hi=0,base=checked, Q=(t+1)*n+t;
 for(let i=0;i<m;i++)for(let j=0;j<n;j++){
  function replay(S){
   let q=0,used=new Set;
   const z=solve(m,n,t,(a,b)=>{let k=a*n+b;if(fresh&&used.has(k))throw Error("repeated reference");used.add(k);return (a===i||b===j)!==S.includes(q++)},fresh);
   if(z[0]!==i||z[1]!==j||q>Q)throw Error([m,n,t,i,j,S,z,q]);hi=Math.max(hi,q);checked++;
  }
  function walk(S,x){replay(S);if(S.length<t)for(let k=x;k<Q;k++)walk([...S,k],k+1)}
  walk([],0)
 }
 out.push([m,n,t,hi,checked-base])
}
console.log({checked,out});
~~~

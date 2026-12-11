# Exact all-lie adaptive cost on sufficiently wide binary pairing boards

Shannon's one-lie strategy extends to arbitrary lie budget t≥1. On an m×n board query (i,j) asks whether the hidden row is i or the hidden column is j. Put r=t+1. If
\[
 m\ge2t+2,\qquad n\ge rm+2r(t+2)+r-1,
\]
the exact worst-case adaptive budget is **rn**, even when references cannot repeat. Without the nonrepetition requirement the same proof works for m≥2. The width condition is sufficient, not claimed sharp; the special one-lie theorem already has a better cutoff.

## Lower bound and the known-row subroutine

The first query can be answered truthfully with its row the hidden one. It carries no column information and uses no lie. The rest are equality queries on n possible columns (and possibly constant queries). With u lies and a known row, follow an all-negative equality transcript until exactly two candidates remain. Each discarded candidate required at least u+1 tests. If the last two already received v,w tests their remaining allowances are u−v and u−w, allowing the adversary to force another 2u−v−w+1 distinguishing tests. This yields (u+1)n−1, hence rn overall with u=t.

The known-row upper bound is also (u+1)n−1. Choose an untested sentinel column; make u+1 equality tests on every other column. Existing valid equality replies in those columns may be reused. If H is the total number of positives and h_j the positives at j, compatibility at the sentinel costs H lies and at j costs H+u+1−2h_j. At most one nonsentinel is plausible: it must have 2h_j≥H+1. If both it and the sentinel survive, their remaining allowances sum to at most u−1; at most u additional queries at that nonsentinel resolve the ambiguity. In particular the sentinel remains untouched.

## Unknown row: isolate the one-wasted-probe branch

Reserve r globally distinct query columns for every row, using different columns over the whole reserved scan. At the first positive only, if it is on that row's first query, skip the rest of its reserved queries. Complete every other reserved set. True rows in a complete set must score at least one, and the skipped row already scored. There are at most t+2 positive rows, since outside the true row there is at most one genuine positive in the reserved scan (its column labels are globally distinct), plus at most t lies.

**Hard branch.** If the first positive was on the first query of its row and is the only positive in the entire scan, its row is known: all other rows got r negatives. Exactly one probe in the true row is wasted. Use the known-row upper bound with t lies, recycling every other probe as an equality reply, and take a sentinel outside the reserved columns. The total is at most rn.

**All other branches.** Validate the candidate rows with 2r queries each in globally fresh columns, never reusing a column even across candidate rows. True scores at least t+2; false scores at most t+1. If a negative in the true row has occurred in the scan or validation, a lie is already spent. Otherwise at least one positive in the original scan is outside the true row: if none were, the first positive would have been the very first query in the true row, and skipping would give the hard branch. Confirm the column of such an outside positive using r further equality tests. All positive confirms the column (a false column would require r lies); the first negative proves one lie has been spent, and this confirmation column can serve as the untouched sentinel in a fresh known-row search. “Untouched” here means not queried in that new subroutine; the earlier replies are deliberately discarded. If no confirmation was needed, choose any sentinel.

With at most t−1 lies left, the new equality search costs at most tn−1. The preceding scan, validation and confirmation together cost at most rm+2r(t+2)+r. The stated width bound therefore gives at most rn total.

All references can be distinct. In the hard branch each queried column needs at most r+t=2t+1 wrong rows in total; outside the hard branch globally fresh validation columns mean that every nonsentinel column has at most one previously used row. The t−1 subroutine needs at most 2t−1 new wrong rows there. The confirmation step has room for its r wrong rows in addition to the original outside-positive reference, since m−1≥2t+1≥r+1. The confirmation column is never queried again. The width bound also ensures enough globally fresh validation columns.

## Replay

The solver below was exercised in 12,500 seeded tests for t=1 through 5, including clean transcripts and lies at randomly chosen positions, checking the target, total cost, and no repetition. The maximum of these random tests was the exact budget for t=1,2. The analytical lower bound covers every t independently of the replay.

~~~js
function solve(m,n,t,oracle){
 const r=t+1, prefix=[],used=Array.from({length:n},()=>new Set);let first=null;
 function ask(i,j){if(used[j].has(i))throw Error("repeat");used[j].add(i);return +oracle(i,j)}
 function eq(i,j){let k=0;while(k===i||used[j].has(k))k++;if(k>=m)throw Error("no refs");return ask(k,j)}
 for(let i=0;i<m;i++)for(let z=0;z<r;z++){let j=r*i+z,y=ask(i,j);prefix.push({i,j,y,z});if(y&&first===null){first={i,j,y,z};if(z===0)break}}
 const hard=first.z===0&&prefix.filter(x=>x.y).length===1;
 function known(i,u,s,old=[]){
  let B=Array.from({length:n},()=>[]);
  for(const {j,y} of old)B[j].push(y);
  for(let j=0;j<n;j++)if(j!==s)while(B[j].length<u+1)B[j].push(eq(i,j));
  const h=B.map(z=>z.reduce((a,b)=>a+b,0)),H=h.reduce((a,b)=>a+b,0);
  let P=Array.from({length:n},(_,j)=>[j,j===s?H:H+u+1-2*h[j]]).filter(([,c])=>c<=u);
  if(P.length===2){let x=P.find(([j])=>j!==s)[0];for(let k=0;k<u&&P.length===2;k++){let y=eq(i,x);P=P.map(([j,c])=>[j,c+ +(y!==+(j===x))]).filter(([,c])=>c<=u);}}
  if(P.length!==1)throw Error("undecoded");return [i,P[0][0]]
 }
 if(hard)return known(first.i,t,n-1,prefix.filter(x=>x.i!==first.i));
 const may=[...new Set(prefix.filter(x=>x.y).map(x=>x.i))];let col=r*m, trueRow=[], neg=false;
 for(let i of may){let z=0;for(let k=0;k<2*r;k++)z+=ask(i,col++);if(z>=t+2){trueRow.push(i);neg=z<2*r}}
 if(trueRow.length!==1)throw Error("row");
 let i=trueRow[0];if(neg||prefix.some(x=>x.i===i&&!x.y))return known(i,t-1,n-1);
 let {j}=prefix.find(x=>x.i!==i&&x.y);for(let k=0;k<r;k++)if(!eq(i,j))return known(i,t-1,j);return [i,j];
}
let state=477; const rand=n=>(state=(Math.imul(1664525,state)+1013904223)>>>0)%n;
for(let t=1;t<=5;t++){let r=t+1,m=2*t+2,n=r*m+2*r*(t+2)+r-1,hi=0;
 for(let z=0;z<2500;z++){let a=rand(m),b=rand(n),Q=0,errs=new Set();
  for(let k=0;k<t;k++)errs.add(rand(r*n));if(z%5===0)errs.clear();
  let ab=solve(m,n,t,(i,j)=>(i===a||j===b)!==errs.has(Q++));
  if(ab[0]!==a||ab[1]!==b||Q>r*n)throw Error([m,n,t,a,b,ab,Q]);
  hi=Math.max(hi,Q);
 }
 console.log({t,m,n,hi});
}
~~~

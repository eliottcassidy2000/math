# Residue matching alone prices the deletions in three prime-collar witnesses

The [21-omission witness](https://github.com/eliottcassidy2000/math/blob/76b92a426d70a54219fea5d39005f8b05ce13118/research/gilbreath_prime_deletion_cost_barrier_and_exact_minimum_21_20261214.md) has two genuine terminal transitions. The earlier [41-label audit](https://github.com/eliottcassidy2000/math/blob/5ac4d9491a981e57d904d57f5d3ac8c599be6668/research/hardy_gilbreath_skipped_history_two_successor_collar_audit_20261214.md) finds two one-transition witnesses under a gap cap. The [rank-shift wheel theorem](https://github.com/eliottcassidy2000/math/blob/07e815d9a1caa1c6aa0e90b731dc4445ea098358/research/gilbreath_terminal_prime_collar_rank_skip_wheel_bound_20261214.md) controls collars with very few skips. Here the task is different: compute the *least possible deletion cost* compatible with specified prefix, label count and collar, under residue matching only.

Use zero-based genuine ranks. Fix a true prefix ending at rank h and require the very next genuine prime p_(h+1) to be skipped. Let N be the retained label count, R the number of final transitions required genuine, so the terminal substring has R+1 labels beginning at retained position i=N−1−R>h. Require every retained label to match its genuine-index mod-M residue (M=8 in the table). No fold, gap size, primality-pattern heuristic, or wall filter enters the optimization.

**Greedy lemma.** Match the residue pattern from positions h+1 through i−1 by choosing each earliest available genuine prime, excluding rank h+1 for the first choice. The resulting endpoint g is never later than any other matching endpoint by induction. Now find the first contiguous occurrence of the terminal residue substring in the genuine residue word beginning strictly after g (and after h+1 if the suffix is the first retained label after the fixed prefix). Its last rank is the smallest possible full endpoint: the greedy head and this occurrence realize it, while every other head can only delay the earliest occurrence. Subtract N−1 to get the exact minimum omissions. This uses a linear scan for the head and a standard linear substring match for the collar. No fold replay can improve this arithmetic lower bound, although it can rule out many arithmetic minima. Once the endpoint is minimized, count all arithmetic histories to that endpoint by the standard subsequence-count DP with prefix sums.

| Fixed prefix ends | N | Required final transitions | Minimum omissions | First optimal collar | Matching histories at this minimum |
|---:|---:|---:|---:|---|---:|
| 47 | 24 | 1 | 31 | 251,257 | 805 |
| 47 | 26 | 1 | 40 | 313,317 | 3,356 |
| 151 | 45 | 2 | 21 | 311,313,317 | 95 |
| 47 | 41 | 2 | 79 | 647,653,659 | 445,987,248 |

Thus the first three spurious-wall examples not only pass the older search: **each attains the arithmetic-only minimum** for its specific length, collar and exact first skipped prime. In particular the 21-omission example is residue-optimal in its own locked family before any cap or wall test is applied. The last line is arithmetic-only and is not a wall witness. These counts do not replace the global 20-omission exclusion in the linked work, which has no fixed first deletion or horizon of just 45 labels.

```js
const P=[],S=new Uint8Array(5000);
for(let x=2;x<S.length;x++)if(!S[x]){P.push(x);for(let j=x*x;j<S.length;j+=x)S[j]=1;}
function solve(q,N,R,M=8){
 const h=P.indexOf(q),i=N-1-R;
 if(i<=h)throw Error("unsupported collar already inside the locked prefix");
 let g=h;
 for(let k=h+1;k<i;k++){
  g+=k===h+1?2:1;while(g<P.length&&P[g]%M!==P[k]%M)g++;
 }
 for(let j=Math.max(g+1,h+2);j+R<P.length;j++){
  let yes=true;
  for(let k=0;k<=R;k++)if(P[j+k]%M!==P[i+k]%M)yes=false;
  if(!yes)continue;
  let a=Array(j+1).fill(0n);a[h]=1n;
  for(let k=h+1;k<i;k++){
   let b=Array(j+1).fill(0n),p=0n;
   for(let l=h+1;l<j;l++){p+=a[l-1];if(P[l]%M===P[k]%M&&(k!==h+1||l!==h+1))b[l]=p;}
   a=b;
  }
  return [j+R-(N-1),P.slice(j,j+R+1),String(a.slice(0,j).reduce((x,y)=>x+y,0n))];
 }
 throw Error("extend sieve");
}
const got=[[47,24,1],[47,26,1],[151,45,2],[47,41,2]].map(a=>solve(...a));
if(JSON.stringify(got)!==JSON.stringify([
 [31,[251,257],"805"],[40,[313,317],"3356"],[21,[311,313,317],"95"],
 [79,[647,653,659],"445987248"]
]))throw Error("arithmetic floor");
console.log(got);
```

No claim is made that either this lower bound grows linearly in general or that these residue-only histories are counterexamples on the genuine prime tape.

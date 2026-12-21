# Complementary secants distinguish the two Klein-seam menus at every fault budget

Allow independent answers to repeated interval queries in the [four-label secant model](https://github.com/eliottcassidy2000/math/blob/05085405a8d78ec9ec7931ff1a6e09a086938a5e/research/nemenyi-gilbreath-klein-four-secants-split-fault-frontier.md). With at most t lies the optimal adaptive depths are

| Fixed fourth-row label | Adaptive | Fixed |
|:--|--:|--:|
| 0012002 | 3t+2 | 3t+2 |
| 0012020, 0012222, 0012200 | 2t+2 | ceil(4(2t+1)/3) |

The second row needs only the two complementary ternary secants, x+y and x−y. Their only collisions are the two disjoint diagonals of the bit square.

## All-state adaptive law for the complementary menu

A live candidate carries its remaining lie allowance; eliminated candidates are ignored. With at least two live candidates let u and v be the two largest allowances. The exact cost is **u+v+1**, except when all four candidates are live and have equal allowances t, in which case it is **2t+2**. With one live candidate no query is needed.

The two-candidate bound u+v+1 is mandatory: an adversary can keep both candidates live for u+v separating replies by spending at most their combined allowances; any nonseparating reply costs neither. At the four-way tie, each allowed first query has a collision, so at least two candidates retain their entire allowance. This needs another 2t+1.

For the upper bound, choose one of the complementary ternary reports as follows. With a unique maximal candidate, choose the report that makes it a singleton. With two or three maximal candidates, choose the report that separates all of them. This is always possible: among three corners only one diagonal is wholly present, and only one of the two ternary reports merges that diagonal. Now every pair achieving the largest allowance sum loses at least one unit at every reply. The only induction issue is a move into a new four-way tie. With a unique maximum, equalizing all four would have to reduce that maximum while holding the other three fixed (if their previous levels differ, reducing at most one cannot accomplish the equality at the higher level). More directly, the only tie with a drop of just one in the top-pair sum would need the maximum to drop from m to m−1, each other candidate already to be at m−1, and all three others to match the same reply. A ternary class has size at most two, so this is impossible. When the maximum was shared and the state not already tied, a new tie drops the top-pair sum by two. At an initial four-way tie, every actual answer either makes the successor nontied or reduces all allowances; in both cases the claimed 2t+2 bound follows. Answers outside the report alphabet reduce every allowance. The induction can be taken on total live allowances plus the number of live candidates, which falls at each informative step.

## The single-mixed menu

Restrict to 00,01,11. On this triple each nonconstant permissible report is binary with a two-candidate class. On each query give that class's answer while all three are live. This spends at most one unit per query until the first elimination. If an elimination happens at step q, the two survivors still have combined remaining allowance at least 3t−q+1, so they require at least 3t−q+2 further separating replies. If there is no elimination, decoding is impossible. This proves 3t+2 even with feedback. Fixed counts t+1,t+1,t of x,y,x−y attain the bound.

For the full menu, distance d requires every sum of all multiplicities except one to be at least d: the worst side pairs drop one of the two binary counts, and the diagonals drop one of the two mixed counts. The four inequalities sum to 3n≥4d. A balanced allocation among four types attains ceil(4d/3), since its largest count is ceil(n/4). Put d=2t+1 for correction. These are exact finite readout bounds, not assumptions about available prime probes.
```js
const queries=[[0,0,1,1],[0,1,0,1],[0,1,2,0],[0,1,1,2]];
for(let cap of [3,4]){
 const memo=new Map();
 function f(s){
  if(s.filter(x=>x>=0).length<=1)return 0;
  const key=s.join();if(memo.has(key))return memo.get(key);
  let ans=Infinity;
  for(const q of queries.slice(0,cap)){
   let w=0;
   for(const y of new Set(q.filter((_,i)=>s[i]>=0))){
    const v=s.map((x,i)=>Math.max(-1,x-(q[i]!==y)));
    if(v.join()===key){w=Infinity;break;}
    w=Math.max(w,1+f(v));
   }
   ans=Math.min(ans,w);
  }memo.set(key,ans);return ans;
 }
 for(let t=0;t<=10;t++)if(f([t,t,t,t])!==(cap===3?3:2)*t+2)throw Error(t);
 if(cap===4)for(let a=-1;a<=5;a++)for(let b=-1;b<=5;b++)
 for(let c=-1;c<=5;c++)for(let d=-1;d<=5;d++){
  const s=[a,b,c,d],q=s.slice().sort((x,y)=>y-x);
  const target=q[1]<0?0:q[0]+q[1]+1+(a===b&&b===c&&c===d);
  if(f(s)!==target)throw Error(s);
 }
}
```

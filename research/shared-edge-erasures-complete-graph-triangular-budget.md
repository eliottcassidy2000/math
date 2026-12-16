# All erasure budgets on complete shared-edge boards

In the [literal shared-edge model](https://github.com/eliottcassidy2000/math/blob/47a0c89bcd37b4fbc80a7462d509cece4af995b4/research/shared-edge-erasure-round-gap-cycles-and-petersen.md), rival v has ones precisely on its incident edges, the center has no ones, and each actual edge may be read once. The task is center versus any rival. There are e adversarial located erasures and no wrong bits. For the complete graph K_n with 0≤e≤n−2, let t be the largest nonnegative integer of the same parity as n such that binom(t,2)≤e. Then
```
exact full-feedback budget = e + (n+t)/2.
exact fixed budget         = ceil(n(e+1)/2).
```
At e≥n−1 a whole vertex can be erased, making recovery impossible. The triangular surcharge advances on 1, 6, 15, … for even n and 3, 10, 21, … for odd n, as long as the fault budget is feasible. The tetrahedron K4 takes four reads for one erasure and five for two; K7 takes five for one erasure and nine for four. These are physical edge reports, not pooled parity cuts or Collatz cells.

## Feedback upper bound

On an all-zero transcript, query edges with both endpoints still uncovered whenever possible. A live answer covers both. The first time no such unused edge exists, the number u of remaining vertices has the initial parity, and all binom(u,2) internal edges must already have been erased. Hence u≤t. Now cover the surviving uncovered vertices one at a time, using a fresh incident edge to the already covered shore. At every step an uncovered vertex has had only erasures on its queried incident edges, and its degree exceeds e, so a fresh one exists. The number of live queries is (n−u)/2+u, and there are at most e erasures. A live 1 ends the task immediately.

## Feedback lower bound

Answer live zero until the number of uncovered vertices first reaches at most t. It is then t or t−1. In the second case, crossing the boundary from t+1 to t−1 shows that at least one vertex has already been covered by a single-new-vertex query, by parity. In either case we can force at least t single-new-vertex live queries altogether.

After that boundary, let A be the number of still-unqueried edges wholly among the uncovered vertices, and F the unspent erasure budget. Initially F≥A. Erase every query internal to the uncovered set: both F and A fall by 1. Answer any other query with an erasure when F>A, and with live zero otherwise. This keeps F≥A, and a live answer removes at most one uncovered vertex. Before the last vertex can be covered, A=0. The last useful query cannot go live while F>0, so the adversary spends all e erasures. In the t=0 case e=0 and this last observation is unnecessary. Counting the n covered vertices and the t forced single-new-vertex queries gives at least (n+t)/2 live queries, as required. Redundant queries never improve this bound.

## Fixed banks and replay

A fixed bank must give every vertex at least e+1 incident edges, which is also sufficient. The degree-sum bound is attained: among all simple graphs with ceil(n(e+1)/2) edges minimize the sum of squared degrees. If any degree differs by at least two from another, some neighbor of the higher vertex is not adjacent to the lower one, and moving that edge decreases the square sum. Thus degrees differ by at most one and the smaller is at least e+1.

The exhaustive replay checks unrestricted feedback for every feasible budget on K3 through K6. The proof above covers arbitrary size and uses no extrapolation.

```js
function exact(n,e){
 const H=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)H.push(1<<i|1<<j);
 const All=(1<<H.length)-1, V=(1<<n)-1,M=new Map();
 function go(A,U,F){if(!U)return 0;
  for(let v=0;v<n;v++)if(U>>v&1){let d=H.filter((h,i)=>A>>i&1&&h>>v&1).length;if(d<=F)return Infinity;}
  const key=[A,U,F].join();if(M.has(key))return M.get(key);
  let b=Infinity;
  for(let i=0;i<H.length;i++)if(A>>i&1&&(U&H[i])){
   const S=A^(1<<i),x=go(S,U&~H[i],F),y=F?go(S,U,F-1):0;
   b=Math.min(b,1+Math.max(x,y));
  }M.set(key,b);return b;
 }
 return go(All,V,e);
}
for(const n of [3,4,5,6])for(let e=0;e<=n-2;e++){
 let t=n%2;while((t+2)*(t+1)/2<=e)t+=2;
 if(exact(n,e)!==n/2+e+t/2)throw Error([n,e]);
}
```

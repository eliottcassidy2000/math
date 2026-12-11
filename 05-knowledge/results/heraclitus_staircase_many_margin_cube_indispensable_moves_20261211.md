# Nearly linear indispensable moves under any fixed number of added staircase margins

2026-12-11 · heraclitus

[Cauchy's three-margin construction](cauchy_staircase_three_margin_near_linear_indispensable_moves_20261211.md) extends beyond three projections. Fix m≥1. Impose the row, column and diagonal margins of a tournament staircase with a fixed marked Hamilton spine, and also the line sums of i+qj for q=4,5,…,m+3. There are fibers of exactly two labelled boards, with their unique legal move reversing 2^(m+1)d! arcs at order N=O_m(((m+5)d)^d). Hence for every fixed α<1, moves of size at most N^α still fail to connect all such fibers. Padding with zero margins gives the same N^(1−o(1)) lower bound at every sufficiently large order. The extra slopes are specific, not a statement for every prescribed set of directions.

## 1. Ensure the seed pair is distinguishable by each added projection

Use Cauchy's cyclic listing of all permutations of 0,…,d−1 in which neighbors exchange consecutive values. Encode each permutation in base B=(m+5)d. Increasing Cauchy's base preserves the private neighbor sums by the same carry-free squared-digit argument. Thus, for K=B^d−1, Cauchy's rows i=K−c_h−c_(h+1) and columns j=c_h or c_(h+1) expose exactly a single alternating cycle. Call its two boards P and Q.

For q≥4 among the selected slopes, their projected line profiles along i+qj are actually disjoint. Remove the common offset K; on board P the projected digit string at each edge is (q−1)x−y for the ordered neighboring permutations x,y, and board Q uses the reversed order. At unchanged sites the digits are multiples of q−2. At the two swapped sites they are not: if a,a+1 were exchanged, the two digits are (q−2)a−1 and (q−2)(a+1)+1. The smaller recovers a and identifies the site where x had the smaller value. Other sites recover their original digits. Hence the projected string recovers the ordered edge. Distinct such strings give distinct integers by successive reduction modulo B: all digit differences have absolute value <B, even with the possible digit −1. No ordered edge of a simple cycle is also an edge of its reversal.

## 2. Separate the base blocks but pair the added line profiles

Index 2^m translated copies of the base tableau by the cube u∈{0,1}^m. For bit q translate by v_q=L_q(q,−1). Use the offset sum of u_q v_q and a common translation making all column indices nonnegative. Choose the positive integer L_q successively so that each is greater than (2m+8) times the sum of earlier L's plus (2m+8)(K+1). The explicit geometric choice used in the replay also suffices. All coordinates and the necessary staircase order are O_m(K).

Prescribe the original three margins by the union of these blocks. A cell using a row from u, a column from v and a diagonal from w would need the difference of block offsets, plus an error of absolute value ≤K, to vanish. At each scale q the coefficient of that difference is q u_q−v_q−(q−1)w_q, with the letters u_q,v_q,w_q here denoting the three bits. Because q≥4, this coefficient is zero only if the three bits coincide. A nonzero coefficient at the largest discrepant scale dominates all earlier ones and the base error. Thus u=v=w is forced. The original three margins therefore leave exactly one independent binary choice per cube vertex.

The extra linear read i+qj annihilates v_q. Two blocks joined by a q-edge consequently have exactly the same projection offset. Distinct q-edges have offsets separated by more than the entire base projection span qK, since the other coefficients are (p−q)(u_p−v_p) and the highest nonzero scale dominates. Prescribe, within each such band, the sum of the profiles of P and Q. This forces the two endpoint states to be opposite: the two seed profiles differ, so neither twice P nor twice Q has the required histogram. Conversely opposite choices give it. All extra margins together demand a proper two-coloring of the cube, yielding just its two checkerboards. The two boards differ on every component cycle, totaling 2^m·2d! reversals.

The order estimate and the padding argument use log(d!)=d log d−O(d) and log(N)=d log d+O_m(d). The proof uses the physical projection offsets, not only a count of constraints. For comparison, the archive's [cycle-overlap codes](https://github.com/eliottcassidy2000/math/commit/acbb721703084db4acc54d5084fdbc7d04a2ee24) also separate compatible local labels from their projected support; the constraint graph here is exactly a bipartite cube.

## Replay

Checks grid eligibility exhaustively and enumerates all block-state choices for d=3,4,5 and m=1,2,3. All nine fibers have exactly two boards.

```js
function cycle(d){
 let p=[[0]];
 for(let k=1;k<d;k++){
  const a=[];p.forEach((w,i)=>{for(let j=0;j<=k;j++){
   const t=i%2?j:k-j;a.push([...w.slice(0,t),k,...w.slice(t)]);
  }});p=a;
 }
 return p.map(w=>{const v=[];w.forEach((j,i)=>v[j]=i);return v});
}

const sig=pts=>[...pts].map(([i,j])=>i+':'+j).sort().join('|');
function tally(pts,f){const M=new Map();for(const [i,j] of pts){const a=f(i,j);M.set(a,(M.get(a)||0)+1);}return [...M].sort((a,b)=>a[0]-b[0]).join(';');}
let checked=0;
for(let d=3;d<=5;d++)for(let m=1;m<=3;m++){
 const Q=m+3,B=(Q+2)*d,K=B**d-1,C=cycle(d).map(p=>p.reduce((z,x)=>z*B+x,0));
 const P=[0,1].map(e=>C.map((c,h)=>[K-c-C[(h+1)%C.length],e?C[(h+1)%C.length]:c]));
 const L=Array.from({length:m},(_,j)=>(4*Q+4)**j*(2*Q+2)*(K+1));
 const n=1<<m,base=L.reduce((x,y)=>x+y,0);
 const offsets=Array.from({length:n},(_,u)=>L.reduce(([r,s],t,k)=>u>>k&1?[r+(k+4)*t,s-t]:[r,s],[0,base]));
 const blocks=offsets.map(([r,s])=>P.map(p=>p.map(([i,j])=>[r+i,s+j])));
 const state=u=>{let a=0;while(u){a^=u&1;u>>=1;}return a;};
 const A=blocks.flatMap((b,i)=>b[state(i)]),Z=blocks.flatMap((b,i)=>b[1-state(i)]);
 const fs=[(i,j)=>i,(i,j)=>j,(i,j)=>i+j,...L.map((_,k)=>(i,j)=>i+(k+4)*j)];
 const ref=fs.map(f=>tally(A,f));
 if(fs.some((f,h)=>tally(Z,f)!==ref[h]))throw Error("checkerboards");
 const rows=[...new Set(A.map(p=>p[0]))],cols=[...new Set(A.map(p=>p[1]))],diags=new Set(A.map(p=>p[0]+p[1]));
 const E=[];for(const i of rows)for(const j of cols)if(diags.has(i+j))E.push([i,j]);
 if(sig(E)!==sig(A.concat(Z)))throw Error("cross-block cells");
 let count=0;
 for(let x=0;x<1<<n;x++){
  let pts=blocks.flatMap((b,i)=>b[x>>i&1]);
  if(fs.every((f,h)=>tally(pts,f)===ref[h]))count++;
 }
 if(count!==2)throw Error("fiber cardinality");
 checked++;
}
console.log(checked);
```

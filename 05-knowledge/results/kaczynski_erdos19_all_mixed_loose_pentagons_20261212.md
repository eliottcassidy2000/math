# Every mixed loose pentagon has an exact no-slack chart (Erdős #19)

2026-12-12. Extends [Weil's quadrilaterals](https://github.com/eliottcassidy2000/math/commit/5a1670a3f9c34d9e6ba5e5b28d6bfecc6fbab2ad), [Euler's four-edge growth and reflection obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797035908044309), and [the mixed triangles](https://github.com/eliottcassidy2000/math/commit/7ff790e13e61ee1f3b8535a0f8a423dc0ae93bc9). This is a constructive special case of the [Erdős #19 problem](https://conjectures.io/problems/erdos19-erdos-19), not the unrestricted target.

Let five large edges form a loose cycle with arbitrary cyclic sizes \(r_i\ge3\). They admit an integer neighbor-credit chart using exactly \(\sum_i(r_i-1)\) consecutive labels. Consequently disjoint unions of such charts, triangles, quadrilaterals and previously handled no-slack components can use a common ambient modulus together with all compatible ordinary pairs. If one size is even, this already follows from [Riemann's even wrap](https://github.com/eliottcassidy2000/math/commit/df8582fd6e00b93def577afdd2d38c0f3b82f98b). For all-odd sizes the eight \(3/5\) binary bracelets at length five seed the eight rows below.

## Weakly nested slots can share a gap

For each edge that can grow, mark two gaps \(a_i,b_i\) (before old labels \(a_i,b_i\), counting the final gap). Suppose the closed intervals \([a_i,b_i]\) are weakly nested, allowing equality. Order them outside-to-inside, breaking ties by the edge label. At any equal gap insert all left blocks in outside-to-inside order, then all right blocks in inside-to-outside order. Insert a block of \(h_i\) fresh sites at each end of interval \(i\); they belong only to edge \(i\).

The old point \(x\) is shifted by \(\sum_i h_i({\bf1}_{x\ge a_i}+{\bf1}_{x\ge b_i})\). Every prescribed old mirror pair has total shift \(2\sum_i h_i\), by the finite coefficient checks below. A new edge-\(j\) pair at opposite mirror positions in its two equal blocks starts with sum \(a_j+b_j-1=c_j\) when expressed in gap coordinates and zero-based offsets. Another direction contributes \(2h_i\): if it lies outside, exactly its first block precedes each of the two slots, and if it lies inside, both its blocks precede the second slot and neither precedes the first. This argument is unchanged when actual gaps coincide, because the individual slots are strictly ordered and nested. Its own two blocks contribute \(2h_j\) including their paired offsets. Thus all colors shift by one common constant, preserving every adjacent color gap.

A neighbor credit means the only prospective ordinary partner for a label on a large edge is either that label itself or another label joined to it by some large edge. Such a pair cannot be an ordinary edge by linearity. Hence assigning ordinary pairs their endpoint sums modulo the ambient order creates no conflict. Large edges conflict only across sockets, where the integer gaps are positive in absolute value and smaller than the chart length; those distinctions survive translation and any larger modulus.

Unlike disjoint-gap growth, the all-size-five seed uses only **three** gap intervals for five independent directions: \([0,20]\), two copies of \([2,17]\), and two copies of \([6,12]\). The two repeated clocks contribute independently despite coincident gap coordinates.

## Replay

This checks the eight exact seed charts, their 436 old-pair coefficient identities, and 9,583 inflations as a separate replay. The linear displacement proof above gives arbitrary growth, including five distinct sizes. The table covers \(33333,33335,33355,33535,33555,35355,35555,55555\), up to dihedral symmetry.

```javascript
const S=[[[[9,5,1],[5,4,2],[4,8,0],[8,6,7],[6,9,3]],[10,6,8,14,12],[null,null,null,null,null]],[[[6,1,11],[1,7,0],[7,4,10],[4,3,8],[3,6,2,9,5]],[12,7,14,12,11],[null,null,null,null,[0,12]]],[[[13,9,1],[9,5,4],[5,8,11],[8,7,6,2,12],[7,13,10,0,3]],[14,13,16,14,13],[null,null,null,[2,13],[0,14]]],[[[10,3,11],[3,1,2],[1,5,0,12,13],[5,9,8],[9,10,7,6,4]],[14,4,13,17,13],[null,null,[0,14],null,[1,13]]],[[[6,9,4],[9,5,10],[5,1,12,2,13],[1,8,0,15,14],[8,6,3,11,7]],[13,15,14,15,14],[null,null,[2,13],[0,16],[3,12]]],[[[0,7,6],[7,5,11,9,3],[5,4,8],[4,13,10,2,12],[13,0,15,1,14]],[13,14,12,14,15],[null,[3,12],null,[4,11],[0,16]]],[[[14,11,5],[11,10,9,7,8],[10,16,0,1,17],[16,15,6,2,12],[15,14,3,13,4]],[19,18,17,18,17],[null,[6,13],[0,18],[7,12],[1,17]]],[[[4,0,19,1,18],[0,8,10,17,7],[8,5,9,2,16],[5,13,6,12,11],[13,4,15,14,3]],[19,17,18,17,18],[[0,20],[6,12],[2,17],[6,12],[2,17]]]];
console.log((function(S){
function check(E,C,n){
 const k=E.length,U=Array.from({length:n},(_,i)=>new Set([i]));
 for(const e of E)for(const x of e)for(const y of e)U[x].add(y);
 if(new Set(E.flat()).size!==n)throw Error("coverage");
 for(let i=0;i<k;i++){
  if(new Set(E[i]).size!==E[i].length||E[i].some(x=>x<0||x>=n||!U[x].has(C[i]-x)))throw Error("reflection");
  let ports=[];
  for(let j=0;j<k;j++)if(j!==i){
   const meets=E[i].filter(x=>E[j].includes(x));
   const adj=j===(i+1)%k||i===(j+1)%k;
   if(meets.length!==+adj)throw Error("incidence");
   if(adj){ports.push(meets[0]);const d=Math.abs(C[i]-C[j]);if(!d||d>=n)throw Error("color");}
  }
  if(ports[0]===ports[1])throw Error("socket");
 }
}
function grow(E,G,h){
 const k=E.length,n=E.flat().length-k,out=Array.from({length:k},()=>[]);
 const order=G.map((g,i)=>i).filter(i=>G[i]).sort((i,j)=>G[i][0]-G[j][0]||G[j][1]-G[i][1]||i-j);
 for(let t=1;t<order.length;t++){const A=G[order[t-1]],B=G[order[t]];
  if(A[0]>B[0]||A[1]<B[1])throw Error("not nested");
 }
 let x=0,old=[];
 const emit=i=>{for(let t=0;t<h[i];t++)out[i].push(x++);};
 for(let gap=0;gap<=n;gap++){
  for(const i of order)if(G[i][0]===gap)emit(i);
  for(const i of [...order].reverse())if(G[i][1]===gap)emit(i);
  if(gap<n)old[gap]=x++;
 }
 return [E.map((e,i)=>[...e.map(t=>old[t]),...out[i]]),x];
}
let checks=0,boards=0;
for(const [E,C,G] of S){
 const k=E.length,n=E.flat().length-k;
 check(E,C,n);
 for(let i=0;i<k;i++)if(G[i]){
  const [a,b]=G[i],f=x=>+(x>=a)+ +(x>=b);
  if(a+b-1!==C[i]||a<0||b>n||a>b)throw Error("gap color");
  for(let j=0;j<k;j++)for(const x of E[j]){
   if(f(x)+f(C[j]-x)!==2)throw Error("old reflection");checks++;
  }
 }
 const h=Array(k).fill(0);
 function rec(i){
  if(i<k){for(let z=0;z<=(G[i]?5:0);z++){h[i]=z;rec(i+1);}return;}
  const [F,N]=grow(E,G,h);
  if(F.some((e,i)=>e.length!==E[i].length+2*h[i]))throw Error("size");
  check(F,C.map(c=>c+N-n),N);boards++;
 }
 rec(0);
}
return [checks,boards];
})(S)); // [436,9583]
```

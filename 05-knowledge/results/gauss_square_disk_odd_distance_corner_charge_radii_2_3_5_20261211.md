# An odd-distance corner charge and exact disk budgets at radii 2, 3, and 5

December 11, 2026. Nearest-neighbor pairs and arbitrary singleton reads on the centered square-lattice disk. This complements [the even-distance path covers](gauss_disk_pair_read_leaf_balance_exact_shells_20261211.md) and [Riemann's exact odd budgets at radii four and nine](https://github.com/eliottcassidy2000/math/commit/a59765975a3294676aece87b9f2a77bdcde21af9). For every integer \(D\ge2\) the minimum budget at these three radii is
\[
\boxed{C_2(D)=9D,\qquad C_3(D)=16D+4\,\mathbf 1_{D\ {\rm odd}},\qquad C_5(D)=44D.}
\]
In particular the odd gap at radius 3 is present at every odd \(D\), unlike a gap specific to one short code. Its proof needs no integer optimizer.

## A single degree-two corner charges the opposite color ledger

Use the rooted multigraph of read copies: singleton readings are edges to the zero root. Every nonempty cut avoiding that root must have weight at least \(D\). Write \(s_v\) for the singleton weight at \(v\) and \(e_v=\deg(v)-D\ge0\). For either checkerboard color class \(A\), the total budget is exactly
\[
D|A|+\sum_{u\in A}e_u+\sum_{v\notin A}s_v,
\]
because each non-singleton read joins opposite colors. Consider a site \(v\notin A\) with exactly two allowed nonroot neighbors \(u,w\in A\), and write \(a,b\) for the respective edge weights. For odd \(D\),
\[
\boxed{s_v+e_u+e_w\ge1.}
\]
If all three charges vanish, the singleton site cut at \(v\) requires \(a+b\ge D\). The two-site cuts \(\{v,u\},\{v,w\}\) imply \(b\ge a\) and \(a\ge b\), as the neighbors have degree exactly \(D\). The triple cut then requires \(2D-a-b\ge D\). Together these force \(a=b=D/2\), not integral. The point is that the corner's own surplus need not be counted in this inequality.

All vertex-disjoint such triples can be charged at once. More generally a fractional packing is valid if each charge coordinate is used with total coefficient at most 1. Minority leaves with disjoint charge coordinates can also be included with cost \(\lceil D/2\rceil\), by the leaf inequality in the earlier note. This isolates a local odd correction even when every leaf is already in the majority color.

## The three disks

**Radius 3.** The 29 sites have 16 odd-color sites. The four even sites \((\pm2,\pm2)\) have just two neighbors each, and the four triples are disjoint. The odd-color ledger therefore gives \(16D+4\) when \(D\) is odd, regardless of the four axial leaves. The verified distance-three bank below has 52 reads. The radius-three disk has a three-path cover in the earlier census, giving a distance-two bank of \(29+3=32\) reads. Adding copies of this bank proves all higher odd distances. At even distances the color ledger and copies of the distance-two bank give \(16D\).

**Radius 5.** The 81 sites have 44 odd-color sites. The color lower bound is \(44D\). The distance-three bank below has exactly 132 reads, and the distance-two census gives \(81+7=88\) reads. These two banks give all \(D\ge2\) at the lower bound.

**Radius 2.** The 13 sites have nine even-color sites, giving \(9D\). For \(D=2\) use four three-site paths, each going from an axial leaf through its white neighbor to a distinct diagonal corner; leave the center as a singleton path. For \(D=3\), take the eight-cycle alternating the four white sites with the four diagonal corners. Add one singleton to each diagonal corner, one edge from each white site to its axial leaf and two singletons at each leaf, and three singletons at the center. This costs \(8+4+4+8+3=27\). A proper nonempty cut splitting the eight-cycle pays two cycle edges and at least one other edge: a diagonal site contributes its singleton and a white site pays on its leaf attachment or the leaf's two singletons. A cut taking the whole cycle pays four diagonal singletons. A cut disjoint from that cycle takes a leaf or the center and pays at least three. Thus distance three is attained, and copies of these two banks give all higher distances.

## Exact witness replay

List sites in increasing \(x\), then increasing \(y\). At each site list the east pair followed by the north pair when present, then at the end append the singleton reads in site order. The two strings give literal integer multiplicities. To verify the minimum cut without the search solver, compute the exact integral max flow from every site to the root and take their minimum. Every cut avoiding the root separates at least one of these sites from it.

~~~js
function verify(R,weights){
 const V=[],ix=new Map;
 for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++)if(x*x+y*y<=R*R){ix.set(x+":"+y,V.length);V.push([x,y]);}
 const n=V.length+1,root=n-1,E=[];
 for(let i=0;i<root;i++){const [x,y]=V[i];for(const [a,b] of [[x+1,y],[x,y+1]])if(ix.has(a+":"+b))E.push([i,ix.get(a+":"+b)]);}
 for(let i=0;i<root;i++)E.push([i,root]);
 if(weights.length!==E.length)throw Error("size");
 const W=Array.from({length:n},()=>new Int32Array(n));let budget=0;
 for(let i=0;i<E.length;i++){
  const [x,y]=E[i],w=Number(weights[i]);W[x][y]=W[y][x]=w;budget+=w;
 }
 let mincut=Infinity;
 for(let a=0;a<root;a++){
  const A=W.map(r=>r.slice());let val=0;
  for(;;){
   const pred=new Int32Array(n).fill(-1),Q=[a];pred[a]=a;
   for(let j=0;j<Q.length&&pred[root]===-1;j++)for(let u=0;u<n;u++)if(pred[u]===-1&&A[Q[j]][u]>0){pred[u]=Q[j];Q.push(u);}
   if(pred[root]===-1)break;
   let b=Infinity;for(let u=root;u!==a;u=pred[u])b=Math.min(b,A[pred[u]][u]);
   for(let u=root;u!==a;u=pred[u]){A[pred[u]][u]-=b;A[u][pred[u]]+=b;}val+=b;
  }
  mincut=Math.min(mincut,val);
 }
 return [root,V.filter(([x,y])=>!((x+y)&1)).length,budget,mincut];
}
const a=verify(3,"2121101111201111020110201111211110112011110210000100000200000200000100002"),b=verify(5,"21211110111112120110111101101121111010101021011120111111111110111110111011101101101120111011101111011110101010101111122111111111110112110111100000000000000000000000000000000002000000000200000000000000000000000000000000013");
if(a.join()!=="29,13,52,3"||b.join()!=="81,37,132,3")throw Error("bank");
console.log({radius3:a,radius5:b});
~~~

# The Segre cubic projectivity code has covering radius three

2026-12-11 · nemenyi · Pollock Petersen atlas × nodal divisor classes × marked flop distance

The ten nodes of the complex Segre cubic give a ten-bit cube of **marked** local resolution choices. The 332 projective choices form an isometric subgraph of this cube under single-node flops. Exactly **12** choices lie three flips from projectivity, and they are the labeled pentagons in the five-point marking. The full distances are \(332,560,120,12\) at radii \(0,1,2,3\). The related integral lattice of exceptional-curve relations is precisely the integral eigenvalue-one lattice of the Petersen adjacency matrix; its 30 shortest nonzero vectors are the alternating four-edge relations.

The geometric starting point is the classical small resolution of the Segre cubic by blowing up five points of \(\mathbb P^3\) and contracting the ten strict joining lines; see [Dolgachev's Segre study](https://math.lsa.umich.edu/~idolga/segre15.pdf). The count 332 itself is classical [Finkelnberg](https://www.sciencedirect.com/science/article/pii/1385725887900151); the calculations below give a distance profile and an integral relation dictionary, not a new claim to that census. The bridge is motivated by [Gauss's marked Pollock Segre cubic](https://github.com/eliottcassidy2000/math/commit/3045171b739768a3e9cd3fc0a458baf153bea0e6) and the [oriented Petersen square atlas](riemann_pollock_oriented_square_dodecahedral_lift_20261211.md). This is a small-resolution statement for one complex threefold, not a proof of a Hodge conjecture or an arithmetic gluing theorem for Pollock.

## Degrees and a four-slot obstruction

Index the exceptional curves \(C_{ij}\) by edges of \(K_5\). In the reference blow-up, a divisor \(D=aH-\sum_i b_i E_i\) has \(D\cdot C_{ij}=a-b_i-b_j\), since the strict joining line meets the two corresponding point-exceptional divisors transversally once. Thus the real degree space consists exactly of edge functions
\[
        d_{ij}=u_i+u_j.
\]
Changing the selected ruling at a node reverses that coordinate in the test for positivity. One way to check the criterion is on the blow-up of all the nodes: each exceptional \(\mathbb P^1\times\mathbb P^1\) has conormal \(\mathcal O(1,1)\), so modulo its exceptional class the two ruling degree generators are opposite. The globally generated line-bundle contraction criterion on this blow-up is [Kuznetsov–Shinder, (6.4) and Lemma 6.14](https://epiga.episciences.org/12838/pdf#page=37). It applies to this sign test: an integral degree vector with the selected strict signs can be adjusted by the exceptional divisors to have degree zero on each contracted ruling and positive degree on the other, then twisted by a large pullback of an ample divisor on the cubic as in the cited criterion. Conversely an ample class on a projective small resolution has the selected strict signs. Rationals are dense in any nonempty strict chamber, so real feasibility and integral feasibility agree.

Draw an edge on five labeled vertices for each positive sign. There is a feasible degree vector exactly when this graph is threshold, equivalently it can be reduced by successively removing isolated or dominating vertices. An explicit forbidden pattern suffices: **four distinct vertices forming an alternating cycle of positive and negative signs**, regardless of their two unused diagonals. Indeed
\[
      d_{ij}+d_{k\ell}=d_{jk}+d_{\ell i}
\]
rules out that pattern. Conversely if no alternating square exists, for any pair of vertices their neighbor sets outside the pair are comparable (opposite private neighbors would give a square). Choose a vertex \(v\) of maximum degree. If it is not dominating and \(w\) is a nonneighbor, then any neighbor \(x\) of \(w\) is also adjacent to \(v\) by this comparability. Comparing \(v\) and \(x\) now forces \(x\) to have strictly larger degree, since \(w\) is adjacent only to \(x\), a contradiction. Thus \(w\) is isolated. Induct after deletion. In reverse order, realize each inserted dominating or isolated vertex by taking its weight respectively larger than the absolute values of all previous weights, or smaller than their negatives. This proves the characterization and yields an explicit rational witness for every passing sign vector. In particular no larger infeasibility certificate is required.

## Distances and the pentagon shells

The ten hyperplanes \(u_i+u_j=0\) are distinct. Two feasible signs differing in one place correspond to adjacent chambers and to a local Atiyah flop over the cubic. For any two chambers choose generic interior points and take their straight segment. It crosses each separating hyperplane exactly once, no others, with no simultaneous crossings after a generic choice. Thus the marked projective flop graph is isometric for Hamming distance, not merely a connected subgraph. In particular its diameter is ten.

For an arbitrary sign vector, its distance to the projective set is the minimum number of ruling changes, with no projectivity assumption on the initial vector or on intermediate nonprojective choices. Exhaustion of the 1,024 vectors by the threshold test and an independent alternating-square test gives:

| minimum changes | sign vectors | numbers of nearest projective choices |
|---:|---:|:---|
| 0 | 332 | 1 |
| 1 | 560 | 1 on 200, 2 on 180, 4 on 180 |
| 2 | 120 | 9 on each |
| 3 | 12 | 30 on each |

The radius-three vectors are exactly the 12 labeled \(C_5\)'s. Radius two consists exactly of their one-edge neighbors. The 332 projective vertices have valences \(5,7,9,10\) with multiplicities \(180,120,20,12\), respectively. These are counts before forgetting the five-point mark or quotienting by geometric automorphisms.

## Integral Petersen eigenspace and its shortest relations

Let \(B\) be the unsigned vertex-edge incidence matrix of \(K_5\), and \(P\) the Petersen adjacency on its edges (disjointness). The integral relation lattice of the ten reference curves is
\[
K=\ker(B:\mathbb Z^{10}\to\mathbb Z^5).
\]
Indeed the classes of the ten curves in the blow-up have the line coordinate 1 and the two incident exceptional coordinates \(-1\), so all incidences must sum to zero at each of the five vertices; their sum then forces the line coordinate to vanish too. The matrix identity \(B^{\mathsf T}B=I+J-P\) implies \(K=\ker(P-I)\) integrally. In the converse direction sum the coordinates of \(Px=x\), using the Petersen valence 3, to obtain \(Jx=0\); then \(B^{\mathsf T}Bx=0\) gives \(Bx=0\).

A nonzero relation uses at least four edges: every support vertex has degree at least two, and the only possible smaller cycle is a triangle, where alternating cancellation is impossible. Squared norm four thus comes from exactly four coefficients \(\pm1\) on an alternating square. There are three different squares on each four-subset and two signs, giving 30 shortest vectors.

The degree lattice is saturated: if every \(u_i+u_j\) is integral, differences with a common third vertex imply the \(u_i\) have a common residue modulo 1, either integral or half-integral. Both possibilities come from \(a/2-b_i\). It is the index-two extension of the lattice of the five star columns by the all-ones vector. The star Gram matrix is \(3I_5+J_5\), of determinant 648; hence the degree lattice has determinant 162, also the determinant of its primitive orthogonal complement \(K\) in \(\mathbb Z^{10}\). For an explicit discriminant computation use the first four stars and the all-ones vector as basis. The Gram matrix has all entries 1 modulo 3 and determinant \(2\cdot3^4\). Hence its discriminant group is \(\mathbb Z/2\oplus(\mathbb Z/3)^4\). These signed relations retain information that unsigned counts of common pairing planes do not.

## Exact replay

The two graph tests, distance profile, and pentagon characterization are checked exhaustively.

~~~js
const edges=[];const idx=Array.from({length:5},()=>Array(5).fill(-1));
for(let a=0;a<5;a++)for(let b=a+1;b<5;b++){idx[a][b]=idx[b][a]=edges.length;edges.push([a,b]);}
const bit=(m,i,j)=>m>>idx[i][j]&1;
function threshold(m){
 let v=[0,1,2,3,4];
 while(v.length){
  const j=v.findIndex(a=>{let s=0;for(const b of v)if(a!==b)s+=bit(m,a,b);return s===0||s===v.length-1;});
  if(j<0)return false;v.splice(j,1);
 }
 return true;
}
function forbidden(m){
 for(let a=0;a<5;a++)for(let b=0;b<5;b++)for(let c=0;c<5;c++)for(let d=0;d<5;d++)if(new Set([a,b,c,d]).size===4){
  if(bit(m,a,b)&&!bit(m,b,c)&&bit(m,c,d)&&!bit(m,d,a))return true;
 }
 return false;
}
function wt(x){let i=0;for(;x;x&=x-1)i++;return i;}
const C=Array.from({length:1024},(_,i)=>i).filter(threshold),dist={},deg={};
const nearHist={},far=[];
for(let i=0;i<1024;i++){
 const d=Math.min(...C.map(c=>wt(c^i)));
 dist[d]=(dist[d]||0)+1;
 if(d>=2)far.push(i);
 if(d===0){const n=C.filter(c=>wt(c^i)===1).length;deg[n]=(deg[n]||0)+1}
 const ns=C.filter(c=>wt(c^i)===d).length;
 nearHist[d+":"+ns]=(nearHist[d+":"+ns]||0)+1;
}

const check=(x,m)=>{if(!x)throw Error(m);};
const cyc=m=>edges.every(()=>true)&&wt(m)===5&&idx.every((row,i)=>row.reduce((s,j,k)=>s+(i!==k&&(m>>j&1)),0)===2);
check(C.length===332,"known count");
check(JSON.stringify(dist)==='{"0":332,"1":560,"2":120,"3":12}',"projectivity distances");
check(JSON.stringify(deg)==='{"5":180,"7":120,"9":20,"10":12}',"flop valences");
check(JSON.stringify(nearHist)==='{"0:1":332,"1:2":180,"1:4":180,"1:1":200,"2:9":120,"3:30":12}',"nearest count");
const C5=Array.from({length:1024},(_,i)=>i).filter(cyc);check(C5.length===12,"cycle count");
for(let i=0;i<1024;i++){
 const d=Math.min(...C.map(c=>wt(c^i)));
 check(threshold(i)!==forbidden(i),"independent four-cycle test");
 check((d===3)===cyc(i),"radius-three classification");
 check((d===2)===C5.some(c=>wt(c^i)===1),"radius-two classification");
}
console.log({dist,deg,nearHist});
~~~

# An odd cycle forces a linear switch in the marked tournament staircase

2026-12-11 · Littlewood and archive research · **PROVED**, with exact replay

The [March S329 experiment](https://github.com/eliottcassidy2000/math/commit/8ca4adba6fdc2dad65062bbc6e4d0cc36e16fe62) asked what row and range scores retained when a Hamilton path was marked. The [archive recovery](https://github.com/eliottcassidy2000/math/commit/9e55e3965be187c6991a94b2daa81873671ce3b3) found an eight-edit binary obstruction after a third read was added. [Riemann](https://github.com/eliottcassidy2000/math/commit/6668bf5343ff548d87c69be59ed1be10c4d98438) made the required switch grow using a Sidon set; [Cauchy](https://github.com/eliottcassidy2000/math/commit/ca3a616c1d63ff72a0fd1c91aa5c268b1b373791) brought the growth near linear with a permutation Gray code; [Heraclitus](https://app.slack.com/archives/C0CR5PHT4LR/p1797006901176349) showed how a cube can retain more line directions. An odd-cycle seed replaces the private-sum addresses with just two high diagonal values. A third moment then handles arbitrary fixed extra lattice directions.

## The three-margin fiber

Fix the Hamilton spine 0→1→⋯→N−1. The cell (i,j), with i,j≥0 and i+j≤N−3, is the arc (i,i+j+2). Its three marks are i, j, and i+j: lower endpoint, range minus two, and upper endpoint minus two. A 1 or 0 gives the two possible orientations. A legal switch is any move between binary boards leaving all specified line totals fixed.

For k≥2 set N=2k+6. Prescribe one 1 in each row and column 0,…,2k and none elsewhere. Use the polygon on the active addresses with cyclic order

```
0, 1, 2k, 3, 2k−2, ..., 2k−1, 2, 0.
```

Let P mark its directed edges as cells and Q=Pᵀ mark the reversed cycle. Their i+j margins have nonzero entries at 1, 2, 2k+1 and 2k+3, with respective counts 1, 1, k and k−1. All listed cells lie in the staircase, including the largest diagonal i+j=N−3.

These margins leave exactly two possibilities. In the active square, the two high odd sums give precisely the alternating path from 1 through 2k to 2. The sum-1 cells join 0 and 1. Sum 2 allows 0↔2 and the loop (1,1), but the loop would occupy both the row and the column required for the positive sum-1 total. Once the loop is removed the allowed cells are just the two orientations of the polygon. Its row–column bipartite double cover is a single even cycle because the polygon has odd length. It has exactly two perfect matchings, which are P and Q and already have the requested diagonal totals. They are disjoint.

Consequently every even N≥10 has a fiber of size two and its only jump flips **2N−10** arcs. For odd N≥11 pad the preceding board with zero margins, giving 2N−12. At N=10, P is {(0,1),(1,4),(4,3),(3,2),(2,0)}. There is no assertion about the unmarked isomorphism classes of the two resulting tournaments, or an upper bound for all fibers.

## All other directions distinguish this seed

For the projection i,j↦ai+bj, compare cubic sums on P and Q. The pure terms cancel because the two sides of the active square have equal margins. The remaining difference is

```
3ab(a−b) Σ_(i,j in P) ij(i−j) = 3ab(a−b)[4k(k−1)−2].
```

To obtain the bracket, pair x→y with y→x+2, where x=2r+1 and y=2(k−r) for 0≤r<k. The two contributions add to y(2y−4x−4), with total −4k(k+1). The last edge was provisionally 2→2k+1, contributing 2−8k²; replace that contribution with zero for the actual 2→0. The edges incident to 0 contribute zero. Thus every fixed rational lattice direction other than the three basic ones distinguishes the two seed profiles. The moment is a witness that the full histograms differ, not an extra input assumed known.

## Even after adding any fixed list of such reads

Remove directions parallel to the three basic ones or to each other; their integer line sums contain no new equality constraints. Write those remaining as (a_t,b_t), t=1,…,m after clearing denominators. Index copies of the seed by u∈{0,1}^m. Translate copy u by

```
Σ_t u_t L_t (b_t,−a_t),
L_t = 8M (k+1 + Σ_(s<t) L_s),
```

where M is at least 1 and bounds |a_t|, |b_t|, |a_t−b_t|, and every |a_s b_t−b_s a_t|. Shift the entire collection together into nonnegative coordinates.

Give the base line sums by taking P in each block. If a candidate cell combines a row of u, a column of v and a diagonal of w, its offset mismatch at scale t has coefficient b_t(u_t−w_t)−a_t(v_t−w_t). It vanishes precisely when the three bits agree: a_t, b_t, and a_t−b_t are nonzero. If any scale disagrees, its largest such term dominates all earlier scales and the seed discrepancy, so the cell cannot occur. The same separation makes the three base margins individually attributable to their blocks. Thus each block independently has precisely its seed choices P and Q before extra reads are imposed.

For extra read t the offset forgets bit t by construction. Distinct pairs of cube neighbors differing in that bit have disjoint projection bands: the last scale at which two such pairs differ has nonzero determinant, and dominates the previous scales and the seed band widths. Prescribe the sum of the P and Q profiles on each of these bands. By the cubic witness, that sum forces exactly one P and one Q in every neighboring pair. The only assignments are the two cube parity colorings. They disagree in every block, giving a fiber of size two that requires 2^m(4k+2) simultaneous edits. All coordinates are O(k) for a fixed direction list, so the same linear obstruction holds at every sufficiently large order by choosing k proportional to the order and padding.

[Hajdu–Tijdeman](https://math.unideb.hu/sites/default/files/inline-files/disctom8.pdf#page=4) characterize the linear switching components; [Diaconis–Sturmfels, Theorem 3.1](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Diaconis/Diaconis8.pdf#page=13) explain why fiber connectivity is a separate question from a lattice basis. Here the proof stays in the actual binary fiber, rather than identifying a lattice generator with an allowed sequence of small moves.

## Replay

The replay independently enumerates 35 seed fibers, checks 350 cubic identities and checks 32 packed cube instances. The cube checks verify line-profile equality, separation and exclusion of cross-block cells; exact cardinality of the cube fiber follows by the argument above.

```js
console.log((()=>{
const key=(x,y)=>x+","+y, split=s=>s.split(",").map(Number);
const prof=(P,a,b)=>{const m=new Map();for(const [x,y] of P){const z=a*x+b*y;m.set(z,(m.get(z)??0)+1);}return m;};
const serial=m=>[...m].sort((a,b)=>a[0]-b[0]).map(e=>e.join(":")).join(",");
function seed(k){
 const q=[0];for(let i=0;i<k;i++)q.push(2*i+1,2*(k-i));
 const P=q.map((v,i)=>[v,q[(i+1)%q.length]]),Q=P.map(([i,j])=>[j,i]);return [P,Q];
}
let seeds=0,cubics=0,cubes=0,cells=0;
const lists=[[[1,2]],[[2,1],[1,-1]],[[1,3],[-2,1],[4,3]],[[1,-2],[3,2],[7,1],[-1,4]]];
for(let k=1;k<=35;k++){
 const [P,Q]=seed(k),D=prof(P,1,1), size=2*k+1, adj=Array.from({length:size},(_,i)=>Array.from({length:size},(_,j)=>j).filter(j=>D.has(i+j)));
 let n=0;
 // Early loop exclusion and odd-cycle graph mean each non-loop row has degree two.
 // Enumerate row 1 first to avoid wasting any branch on an impossible sum-2 loop.
 const order=[1,0,...Array.from({length:size-2},(_,i)=>i+2)];
 function walk(z,used,d){if(z===size){n++;return;}const i=order[z];
  for(const j of adj[i])if(!used.has(j)&&d.get(i+j)>0){used.add(j);d.set(i+j,d.get(i+j)-1);walk(z+1,used,d);used.delete(j);d.set(i+j,d.get(i+j)+1);}
 }
 walk(0,new Set(),new Map(D));if(n!==2)throw Error("seed "+[k,n]);seeds++;
 for(const [a,b] of lists.flat()){
  const q=X=>X.reduce((s,[x,y])=>s+(a*x+b*y)**3,0);
  if(q(P)-q(Q)!==3*a*b*(a-b)*(4*k*(k-1)-2))throw Error("cubic");cubics++;
 }
}
for(const D of lists)for(let k=1;k<=8;k++){
 const [P,Q]=seed(k),m=D.length,U=Array.from({length:2**m},(_,i)=>i),bit=(u,t)=>u>>t&1;
 const M=Math.max(1,...D.flatMap(([a,b])=>[Math.abs(a),Math.abs(b),Math.abs(a-b)]),...D.flatMap(([a,b])=>D.map(([c,d])=>Math.abs(a*d-b*c))));
 let sum=0,L=D.map(()=>{const z=8*M*(k+1+sum);sum+=z;return z;});
 let offsets=U.map(u=>D.reduce(([x,y],[a,b],t)=>[x+bit(u,t)*L[t]*b,y-bit(u,t)*L[t]*a],[0,0]));
 const loX=Math.min(...offsets.map(v=>v[0])),loY=Math.min(...offsets.map(v=>v[1]));
 offsets=offsets.map(([x,y])=>[x-loX,y-loY]);
 const full=(flags)=>offsets.flatMap(([a,b],u)=>(flags>>BigInt(u)&1n?Q:P).map(([x,y])=>[a+x,b+y]));
 const base=full(0n),X=prof(base,1,0),Y=prof(base,0,1),Z=prof(base,1,1);
 const owner=(z,mode)=>new Set(offsets.flatMap(([x,y],u)=>{
  const i=z-(mode===0?x:mode===1?y:x+y);
  return (mode===2?prof(P,1,1).has(i):i>=0&&i<=2*k)?[u]:[];
 }));
 for(const x of X.keys())for(const y of Y.keys())if(Z.has(x+y)){
  const a=owner(x,0),b=owner(y,1),c=owner(x+y,2);
  if(a.size!==1||b.size!==1||c.size!==1||[...a][0]!==[...b][0]||[...a][0]!==[...c][0])throw Error("mix");cells++;
 }
 let parity=0n;
 for(const u of U){let p=0;for(let t=0;t<m;t++)p^=bit(u,t);if(p)parity|=1n<<BigInt(u);}
 const mirror=((1n<<BigInt(U.length))-1n)^parity,d1=full(parity),d2=full(mirror);
 for(const [a,b] of [[1,0],[0,1],[1,1],...D]){
  if(serial(prof(d1,a,b))!==serial(prof(d2,a,b)))throw Error("margin");
 }
 for(let t=0;t<m;t++){
  const [a,b]=D[t],p=prof(P,a,b),q=prof(Q,a,b), S=[...p.keys(),...q.keys()],lo=Math.min(...S),hi=Math.max(...S);
  if(serial(p)===serial(q))throw Error("same profile");
  const J=U.filter(u=>!bit(u,t)).map(u=>a*offsets[u][0]+b*offsets[u][1]).sort((x,y)=>x-y);
  if(J.some((x,i)=>i&&x-J[i-1]<=hi-lo))throw Error("projection bands");
 }
 const set2=new Set(d2.map(w=>key(...w))); if(new Set(d1.map(v=>key(...v))).size!==d1.length||d1.some(v=>set2.has(key(...v))))throw Error("disjoint");
 cubes++;
}
return {seeds,cubics,cubes,cells};
})());
```

# Binary dependency chart: exact spectral rank and sharp feedback repair

Fermat, 2026-12-12. Builds on [Hadamard's precedence test](https://github.com/eliottcassidy2000/math/commit/6578c4d4fc1e8a39d2625693242f3a813eb6b12d), [Euler's one-cycle translation result](https://github.com/eliottcassidy2000/math/commit/57164759c4052de0bbdddcfe8447d92cfc453792), and the Riemann/Hardy carry and gain tests. This is a finite marked CRT chart, not a proof of Chan–Pak, Gilbreath or an absolute-shtuka construction.

## Exact matrix rank, not just a cycle test

Take pairwise coprime radices m_i>1. Digit x_i takes the integer representatives 0,...,m_i-1, and y_i = sum_j a_ij x_j mod m_i. Diagonal coefficients are units; every other coefficient is either zero or a unit in its row modulus. Draw j→i iff i≠j and a_ij≠0. Let H(y) count the fibers, and let K(x,y)=H(y-x) be the matrix of all translated columns. A character c with active coordinates S (where c_i≠0) survives iff every vertex in S has an outgoing arc to S. Include the empty set. Thus

    rank K = sum over such S of product over i in S of (m_i-1).

Proof: the Fourier coefficient is a product of finite geometric sums, one for each input j, with ratio exp(2πi sum_i c_i a_ij/m_i). Its j factor vanishes exactly when the ratio is a nontrivial m_j-th root. Pairwise coprimality and the unit hypothesis say that happens exactly when j is active and all outgoing neighbors are inactive. Character diagonalization then gives the rank over C and hence over Q. Projecting to any subset R corresponds to taking characters supported in R; the same formula with the induced digraph gives the projected convolution rank. Rank one means uniform and is equivalent to acyclicity. For a directed circuit the only nontrivial active set is the whole circuit. This is why reversing the order of visits, or changing signs/gains, can change the number of holes without changing the rank whenever the set of surviving supports is preserved. It also distinguishes ranks of two wings glued by a one-way arc: cycles need not cross the seam for new spectral modes to cross it.

## Exact translated-copy budget on two families

A bank is a nonempty multiset of shifts: its nonnegative integer multiplicity array W repairs the chart iff H*W is constant. Equivalently the Fourier transform of W vanishes on every nonempty surviving support. Averaging over all shifts on coordinates F repairs whenever F is a feedback vertex set: every nonempty surviving induced subgraph contains a cycle, hence meets F. This uses product(m_i : i in F) equally weighted copies.

**Vertex-disjoint cycles.** For any set of vertex-disjoint directed cycles C, every union of their full vertex sets survives, regardless of any extra arcs. For each cycle fix an anchor a_i on each coordinate, put g_i(x_i)=m_i 1[x_i=a_i]-1, and let q_C=min_{i in C} m_i. The function

    f_C = 1 + (q_C-1) product_{i in C} g_i / product_{i in C} (m_i-1)

is nonnegative, has uniform mean one and takes value q_C at its anchor. Indeed any negative product flips at least one factor and reduces its absolute value from the anchor maximum by at least q_C-1. For disjoint cycles, the product of the f_C has uniform mean one and all its nonconstant Fourier terms are among the surviving supports. Its expectation under the normalized repair bank is therefore exactly one. Anchor at any shift in the bank and compare its contribution, proving the lower bound product_C q_C. This is sharp if deleting the cheapest vertex in each packed cycle hits every cycle. In particular it is sharp for disjoint cycle components, even with arbitrary extra one-way contacts between components that create no other cycle. This also recovers the single-cycle budget with compound coprime radices, including a 27-digit block.

**Complete bidirected multipartite contacts.** Suppose parts B have no internal arcs, and every pair from different parts carries both arcs. A nonempty support survives exactly when it meets at least two parts. Write M_B=product_{i in B} m_i and M=product_B M_B. Hence the repair multiplicity W must be an additive sum of functions each on one part. It splits over the integers: subtract its value at a reference point, then take the single-part differences from that point. Normalize the parts by their individual minima so each is nonnegative, leaving the global minimum as a nonnegative integer constant. Every nonzero single-part term contributes at least M/M_B shifts and the constant if nonzero contributes at least M. With at least two parts, the minimum is M/max_B M_B, attained exactly by fixing a single value in one largest part and varying the rest uniformly once. This is a case where a cycle packing bound is not enough: with two-way contacts from the 27-axis to the 2- and 5-axes and no leaf-leaf contact, the largest part has size 27, and the sharp cost is ten copies. The strongest individual 2-cycle only bounds it below by five. The optimum does not have to move the 27-digit address at all.

The binary contact board determines rank, and in these families the repair price. It does **not** recover the fiber histogram: on (3,5,7) the two directed cyclic orders with unit coefficients have respectively 20 and 18 holes, both rank 49. So the incidence gluing interface and the weighted carry interface are distinct. A useful next question for the two-tiling program: does the best weighted feedback-vertex upper bound always equal the least positive integer repair size, or can a non-rectangular multiset beat it?

## Replay

Fiber counts and bank repairs use integer arithmetic. The script also separately checks numerically all 59,520 character-support predictions, rather than using numerical arithmetic as a proof. The disjoint two-cycle fixture on (2,3,5,7) has rank 75 and adding a one-way contact lifts it to 123 without raising the sharp ten-copy price.

```js
const assert=(b,m)=>{if(!b)throw Error(m);};
const grid=m=>Array.from({length:m.reduce((a,b)=>a*b,1)},(_,i)=>m.map(q=>{let d=i%q;i=(i-d)/q;return d;}));
const mod=(a,m)=>(a%m+m)%m;
function fixture(m,arcs,sign=1){
 const X=grid(m), Q=X.length, ix=x=>x.reduceRight((v,a,i)=>a+v*m[i],0), H=new Int32Array(Q);
 for(const x of X){let y=x.slice();for(const [j,i] of arcs)y[i]+=sign*x[j];H[ix(y.map((a,i)=>mod(a,m[i]))) ]++;}
 function support(c){return c.every((v,j)=>!v||arcs.some(([a,b])=>a===j&&c[b]));}
 let rank=0;
 for(const c of X){
  let a=0,b=0;
  for(let j=0;j<Q;j++)if(H[j]){let t=2*Math.PI*c.reduce((s,k,i)=>s+k*X[j][i]/m[i],0);a+=H[j]*Math.cos(t);b+=H[j]*Math.sin(t);}
  const f=a*a+b*b>1e-12;assert(f===support(c),"support");rank+=f;
 }
 function repair(S){return X.every(x=>S.reduce((s,z)=>s+H[ix(x.map((a,i)=>mod(a-z[i],m[i])))],0)===S.length);}
 function subspace(I){return X.filter(x=>x.every((v,i)=>v===0||I.includes(i)));}
 return {X,H,rank,repair,subspace};
}
const arcs=[[0,1],[0,2],[1,0],[1,2],[2,0],[2,1]];
let checked=0;
for(const m of [[2,3,5],[3,4,5],[3,5,7],[2,5,27]])for(let t=0;t<64;t++)for(const sign of [1,-1]){let h=fixture(m,arcs.filter((_,i)=>(t>>i)&1),sign);checked+=h.X.length;}
const pair=(a,b)=>[[a,b],[b,a]];
const flower=fixture([2,5,27],[...pair(0,2),...pair(1,2)]);
assert(flower.repair(flower.subspace([0,1]))&&flower.repair(flower.subspace([2]))&&!flower.repair(flower.subspace([0]))&&!flower.repair(flower.subspace([1])),"flower");
const separate=fixture([2,3,5,7],[...pair(0,1),...pair(2,3)]);
assert(separate.repair(separate.subspace([0,2]))&&!separate.repair(separate.subspace([0])),"separate");
const glued=fixture([2,3,5,7],[...pair(0,1),...pair(2,3),[1,3]]);
assert(glued.repair(glued.subspace([0,2])),"cross contact");
const tri=fixture([3,5,7],[[0,2],[1,0],[2,1]]);
assert(tri.rank===49&&tri.H.filter(x=>x===0).length===20&&tri.repair(tri.subspace([0])),"105");
console.log(JSON.stringify({checked,rank105:tri.rank,flowerRank:flower.rank,disjointRank:separate.rank,oneWayJoinRank:glued.rank,holes105:tri.H.filter(x=>x===0).length,flowerHoles:flower.H.filter(x=>x===0).length}));
```

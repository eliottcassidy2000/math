# Petersen collar multiplication sees the rank-two port but not the 4/3 budget

[All-depth linear stretch](https://github.com/eliottcassidy2000/math/blob/a6fc5ffa20070a183f808d0415a5d180eeb03f79/research/golden-geodesic-petersen-linear-stretch-all-depths.md) and [Euler's perfect-matching transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/d959a3bc65b9678ebd0d0a4ecfdaf8cb87339626/research/petersen-perfect-matching-collar-matrix-stretch.md) show what must persist in the coarse register. This note computes the exact collar Gram, puts it into the two-tiling matrix chart, and exhibits **identical recursive binary parity readouts with different real stretch**.

## Local quadratic port and the cut Gram

Work on the binary cycle space Z of a graph G of maximum degree three. A degree-three vertex sees the even triples, a copy of F₂². The two arc choices on the enlarged ring differ by the full ring. For any linear section with one charged (long-arc) active pattern h, the local charge function q_h is the indicator of h. In two coordinates it is the single quadratic monomial ab plus a linear form, so its polar form is the same for all h:
```
q_h(x+y)+q_h(x)+q_h(y) = a_x b_y + b_x a_y
                       = Σ_(e incident to v) x_e y_e .
```
The last equality follows by taking the third bit to be a+b. At degree two the inputs are (a,a); the local shortest lift is linear, and the two incident dot-product contributions cancel.

Precisely, the image of the even-port map at v has rank deg(v) minus the number of components of G−v meeting a neighbor of v. Necessity is parity within each component; sufficiency pairs the specified selected ports within each component and lifts each pair to a path there. Thus the degree-two Moore cycle has local rank one and no quadratic cost. Deleting a vertex of Petersen leaves its three ports joined through a connected remainder, giving rank two and a nonzero polar determinant. This is a graph calculation, not just a numerology match between degrees.

For a set of vertices W, sum the local charge bits in F₂. Its polar matrix is exactly the named collar form
```
Q_W(x+y)+Q_W(x)+Q_W(y) = Σ_(e crossing W) x_e y_e .
```
Every interior edge cancels twice. In particular the parity of **all** ring charges is a linear functional, even though the integer cost can still be quadratic. Dropping named crossings prematurely can discard a nontrivial collar form.

The allowable crossing masks are precisely the cycle code of the multigraph H obtained by contracting each connected component of either shore. Every allowed crossing word has even incidence at each contracted component; pair ports and route paths inside that component to lift it. Let H have e edges, v vertices and c components, and let D be its incidence matrix. The radical of the dot product on its cycle space is the intersection of cut and cycle spaces. Its dimension is nullity(DDᵗ)−c: write a cut as Dᵗt and ask DDᵗt=0. Thus the collar polar rank is e−v+2c−nullity(DDᵗ). In particular for both shores connected with m crossings it is **m−1 for odd m, m−2 for even m**. The two-crossing collar of an odd Moore cycle has rank zero. A singleton collar in Petersen has m=3, rank two. The named Petersen path on lexicographic vertices {7,0,8} has connected complement and m=5, rank four. This is an exact 3→5 boundary step.

## Literal multiplication in the two-tiling chart

For two row families of cycle words, let U,V be their binary edge matrices. The matrix of cross-collar polar responses is
```
U diag(1_(δW)) Vᵗ.
```
The middle marking is diagonal, and is necessary. This is a direct use of the [square-to-two-tiling dictionary](https://github.com/eliottcassidy2000/math/blob/73dc03e1e37e455b03e444d051ff936d611c9e07/01-canon/theorems/THM-5041-matrix-tiling-pair-dictionary.md): to store that mask using only off-diagonal slots, pass to tagged left/right copies and put the diagonal selector in the cross-block of a larger matrix. Cross-block entries are off the new reflexive diagonal; keep which copy is left and which is right. The two ordered tilings retain these entries. The one-sided marked cross-block can even be made into arcs of a tournament by orienting its reverse block complementarily, but the two-sided symmetric selector is not itself a tournament adjacency. Forgetting the marks, identifying transpose, or throwing away the old diagonal before multiplication is not an equivalent read.

For the real weight, the persistent rank-two port gives the different triangular transfer M=[[3,2],[0,1]] after the first collar, with M^j=[[3,3^j−1],[0,1]]. The contraction above identifies whether the port is present; it does **not** read the nonnegative integer charge passed along that port. This distinguishes the two traces/loss channels in the [9/4 and quarter-trace archive](https://github.com/eliottcassidy2000/math/blob/73dc03e1e37e455b03e444d051ff936d611c9e07/05-knowledge/results/quarter_traces_matrix_tiling_transport_20261209/README.md): affine rescaling is a useful transfer grammar, but 9/4 is not the eigenvalue of this collar, which is 3 together with a persistent eigenvalue 1.

## Exact parity aliases with worse stretch

Use the lexicographic vertices/ports of the [Petersen schedule](https://github.com/eliottcassidy2000/math/blob/a6fc5ffa20070a183f808d0415a5d180eeb03f79/research/golden-geodesic-petersen-linear-stretch-all-depths.md). Write the local charge list by excluded port. The first optimal list h is
```
[0,0,1,0,2,2,0,1,1,0].
```
Toggle the charge at both ends of edge 1 (vertices 0 and 8), from one of the two patterns using that edge to the other. The difference of the two local charge indicators is the shared edge bit at either end, hence the overall parity is unchanged on **every** cycle. On pentagon mask 16771, however, the two toggles raise charge from two to four, changing the write from 19 to 23 (ratio 23/15). Here one named seam alone changes real stretch and is invisible to global parity.

The parity class of h actually contains **984** locally linear one-round lists. Its worst-case ratios are
```
4/3: 24;  13/9: 120;  23/15: 780;  5/3: 60.
```
All 24 minimizers in the earlier census fall in the *same* parity class as schedules with maximum possible stretch 5/3. For recursive comparison, the optimal schedule uses first list h and then [1,2,0,1,0,1,2,2,0,1] forever. Replace those two lists by
```
[0,0,0,0,2,0,2,0,2,2]
[0,0,0,2,0,0,2,0,0,0]
```
respectively. They have identical overall binary charge parity **at each corresponding round on every original word**. On six-cycle mask 438 the replacement charges all six vertices first and four at every later round. Its ratio on that word is 17/9−(2/9)·3^(1−r), approaching 17/9, while the true minimax stays 4/3. No claim is made that their full vector of marked ring outputs agrees: the point is exactly that the full vector or integer cost is a stronger observer.

## Replay of the parity class and recursive witness

```js
const V=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)V.push((1<<a)|(1<<b));
const E=[],I=V.map(()=>[]);
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(V[i]&V[j])){I[i].push(E.length);I[j].push(E.length);E.push([i,j]);}
const B=[];
for(let x=1;x<1<<15;x++){
 if(I.some(J=>J.reduce((s,j)=>s^(x>>j&1),0)))continue;
 const t=I.map(J=>J.every(e=>!(x>>e&1))?-1:J.findIndex(e=>!(x>>e&1)));
 B.push({x,n:t.filter(k=>k>=0).length,t});
}
const C=(H,T)=>T.reduce((s,v,j)=>s+Number(v===H[j]),0);
const h=[0,0,1,0,2,2,0,1,1,0], j=[1,2,0,1,0,1,2,2,0,1], r=[0,0,0,0,2,0,2,0,2,2], s=[0,0,0,2,0,0,2,0,0,0];
const sig=H=>B.map(({t})=>C(H,t)&1).join('');
if(sig(h)!==sig(r)||sig(j)!==sig(s))throw Error('different parities');
const x=B.find(x=>x.x===438);if(x.n!==6||C(r,x.t)!==6||C(s,x.t)!==4)throw Error('witness');
const hist={};for(let a=0;a<3**10;a++){
 let z=a;const H=I.map(()=>{const m=z%3;z=z/3|0;return m;});
 if(sig(H)!==sig(h))continue;
 const max=Math.max(...B.map(({n,t})=>2520*C(H,t)/n));
 hist[max]=(hist[max]||0)+1;
}
if(JSON.stringify(hist)!=='{"1260":24,"1680":120,"2016":780,"2520":60}')throw Error(JSON.stringify(hist));
```

Cross-links: [four-collar transport](https://github.com/eliottcassidy2000/math/blob/73dc03e1e37e455b03e444d051ff936d611c9e07/05-knowledge/results/poset_four_collar_boundary_20261019.md) keeps a true boundary certificate instead of assuming a favorable core survives arbitrary attachment; [fresh Pascal collar](https://github.com/eliottcassidy2000/math/blob/73dc03e1e37e455b03e444d051ff936d611c9e07/research/gilbreath-two-hot-sites-fresh-pascal-collar-query-budgets.md) similarly prices what a finite binary observer reads without calling it the actual arithmetic endpoint; [ternary tournament and Moore-cycle symmetry](https://github.com/eliottcassidy2000/math/blob/73dc03e1e37e455b03e444d051ff936d611c9e07/05-knowledge/results/ramanujan_ternary_tournament_moore_cycle_symmetry_cost_20261212.md) separates a named recursive shape from the extra automorphisms it forgets; and [two-tiling matrix product](https://github.com/eliottcassidy2000/math/blob/73dc03e1e37e455b03e444d051ff936d611c9e07/05-knowledge/results/ramanujan_two_tiling_matrix_product_intrinsic_tournament_frame_20261212.md) explicitly warns against discarding diagonal returns between compositions. None of the collar formulas establishes an RH sign, arithmetic ascent, or a degree-57 Moore graph.

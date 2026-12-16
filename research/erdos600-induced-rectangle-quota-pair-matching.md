# Induced rectangle quota test: occupied cells cannot choose their links

The [exterior Hall test](https://github.com/eliottcassidy2000/math/blob/15155e2ad1a04c7550c43b0c524cd58d4a841ff2/research/erdos600-omitted-cross-capacity-two-shared-quota-law.md) allows a cell to be assigned to up to two eligible links. Inside a single tripartite page the rectangle geometry has a stronger requirement: for a vertex on the third shore, the two neighborhoods fix a rectangle in the common bipartite board. An edge present in that rectangle creates a triangle with that vertex whether or not it was allocated to that link. Here is an exact test for the resulting induced-occupancy relaxation. This is a filter for fixed rectangles on the isolated pages, not itself a page exclusion or a solution to Erdős #600.

## Arbitrary marked rectangles

For each cell let S be the set of rectangles containing it, and let n_S be the count of that Venn type. Require exactly x occupied base cells and exactly e_i occupied cells in rectangle i, with an occupied cell in at most two rectangles. All cells of types |S|≥3 must be empty.

Make a capacitated multigraph on the rectangles. Pair ij has n_{ij} parallel edges. Selecting k_{ij} of these copies represents occupying k_{ij} actual shared cells. Write d_i=Σ_{j≠i}k_{ij}, t=Σ_{i<j}k_{ij}, E=Σ_i e_i. The induced-occupancy test is exactly the conjunction
```
max(0,e_i−n_{i}) ≤ d_i ≤ e_i                for every i
max(0,E−x) ≤ t ≤ E−x+n_empty.
```
Necessity: e_i−d_i is the singleton occupancy, and the total within the union is E−t. Sufficiency: fill the selected pair cells, choose e_i−d_i cells of singleton type i, and fill x−E+t cells outside all rectangles. The Venn types are disjoint, so these choices realize all the stated data at once.

For a fixed t this is a plain prescribed-degree subgraph problem in a multigraph. Add one auxiliary vertex and U_i−L_i parallel edges from i to it, where L_i,U_i are the two bounds on d_i. Require degree U_i at i and degree Σ_i U_i−2t at the auxiliary vertex. Removing the auxiliary edges gives exactly the desired selection. This formulation retains the odd-cycle obstruction lost in ordinary cell-to-link Hall flow.

## Three marked rectangles

For three vertices, k_{ij}=t−d_k with k the remaining vertex. For each integer t in the displayed interval, intersect the allowed interval for d_i with [t−n_{jk},t]. The test at that t is that all three resulting intervals are nonempty and their lower and upper sums bracket 2t. Sufficiency follows because integer interval sums are gapless. This avoids enumerating a common hole board, but **does not enforce the per-link degree constraints**.

A small obstruction already distinguishes the new test from the old one. Take a 2×3 board, each rectangle using both rows and a different pair of columns. Ask for x=5 base edges and e=(3,3,3). Any pair is realizable with five base edges: omit one cell in the column shared by that pair. Both resulting 2×2 rectangles then have all selected vertices of degrees 1 or 2. All three cannot be realized: each cell lies in exactly two rectangles, so five present cells contribute ten incidences, not nine. Yet the relaxed cap-two quota test passes even on that five-cell board: simply do not allocate one incidence from the undamaged rectangle. In the general test the odd-sum obstruction is one of the possible failures of the pair multigraph, not a Hall deficit.

The replay compares the closed three-rectangle criterion with direct enumeration for every ordered triple of rectangular footprints on a 2×3 board, including the empty footprint, and every possible edge total and quota tuple: **2,401,000 checks**. Applying it to a page still requires common geometric footprints and independent checks that every link vertex has degree 1 or 2.

```js

const pop=x=>{let c=0;for(;x;x&=x-1)c++;return c};
function solve(n,e,x){
 const L=e.map((q,i)=>Math.max(0,q-n[1<<i])),E=e.reduce((a,b)=>a+b,0), P=n[3]+n[5]+n[6];
 for(let t=Math.max(0,E-x);t<=Math.min(P,E-x+n[0]);t++){
  const a=L.map((q,i)=>Math.max(q,t-n[7^(1<<i)])),b=e.map(q=>Math.min(q,t));
  if(a.every((q,i)=>q<=b[i])&&a.reduce((x,y)=>x+y,0)<=2*t&&2*t<=b.reduce((x,y)=>x+y,0))return true;
 }return false;
}
const Q=[0];for(let r=1;r<4;r++)for(let c=1;c<8;c++){
 let p=0;for(let i=0;i<2;i++)for(let j=0;j<3;j++)if((r>>i&1)&&(c>>j&1))p|=1<<(3*i+j);Q.push(p);
}
let tests=0;
for(const A of Q)for(const B of Q)for(const C of Q){
 let n=Array(8).fill(0);for(let i=0;i<6;i++)n[(A>>i&1)+2*(B>>i&1)+4*(C>>i&1)]++;
 const directly=new Set;
 for(let X=0;X<64;X++)if(!(X&A&B&C))directly.add([pop(X),pop(X&A),pop(X&B),pop(X&C)].join());
 for(let x=0;x<=6;x++)for(let a=0;a<=pop(A);a++)for(let b=0;b<=pop(B);b++)for(let c=0;c<=pop(C);c++){
  if(solve(n,[a,b,c],x)!==directly.has([x,a,b,c].join()))throw Error([n,a,b,c,x]);tests++;
 }
}
const no=[0,0,0,2,0,2,2,0];if(solve(no,[3,3,3],5))throw Error("odd-triangle fixture");
console.log(tests);

```

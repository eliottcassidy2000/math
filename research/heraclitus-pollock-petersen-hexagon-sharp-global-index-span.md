# A Petersen hexagon supports an exact minimum-span Pollock family

The [fixed-center obstruction](https://github.com/eliottcassidy2000/math/blob/0c55e0b6a5453c5561af29d2086611d038631389/05-knowledge/results/pollock_five_uniform_cutoff_minor_mass_center_limits_20261209.md) shows that a Pollock witness cannot always sit close to its mean. Here the range lower bound is attained sharply on an explicit infinite family; the answer is exact at each target, not only asymptotic.

Write F(u)=(u³−u)/6, so u≥2 gives positive tetrahedral numbers and u=1 gives zero for padding. For m≥0 set

    C = 270m²+253m+59,        R = 15m+7,
    A = C−6m−3,              B = C+9m+4,
    N = 5F(C)+(71m²+67m+16)/2.

Then N=3F(A)+2F(B), and **every representation of N by five nonnegative tetrahedral summands has index span at least R**. Padding with zeros includes the at-most-five convention. This proves that the exact minimum span is R and that its ratio to √C tends to √(5/6). The five indices use total 5C−1, one less than the largest total not ruled out by convexity. This does not give a five-term cover of arbitrary targets.

## Why five slots give a six-cycle inside the cubic Moore graph

The ten unordered pairs of the five slots are the vertices of the Petersen graph, adjacent on disjointness, as in the [Pollock port dictionary](https://github.com/eliottcassidy2000/math/blob/0c55e0b6a5453c5561af29d2086611d038631389/05-knowledge/results/petersen_pollock_chanpak_20261208/POLLOCK-PORTS.md). For five numbers with mean μ, their squared deviations sum to one fifth of the sum of squared differences over those ten ports. On an interval of length w the variance function is convex in each coordinate, so a worst tuple can be put at endpoints. Splitting the five slots 3+2 makes six of the ten pair differences nonzero, the largest possible count. These six ports induce a cycle C6 in Petersen: each cross pair is disjoint from two cross pairs at the opposite two-slot endpoint, and the graph is connected. So the exact factor 6/5 comes from a hexagon inside the degree-three diameter-two Moore graph. This does not confuse the hexagon with a degree-two Moore graph, whose extremizers are odd cycles.

## The exact lower bound on span

Put D=N−5F(C); the displayed polynomial gives 0<D<C. The differences F(u+1)−F(u)=u(u+1)/2 strictly increase. At total index sum 5C, the minimum is the balanced tuple (C,…,C). Any unbalanced tuple can be smoothed to it by steps replacing two indices with their nearest inward pair. The last nontrivial step starts at (C−1,C+1) in two slots, so the original value is at least 5F(C)+C. At total 5C+1 the minimum is 4F(C)+F(C+1)≥5F(C)+C, and larger totals cannot reduce the minimum. Thus every witness for N has index total ≤5C−1.

Suppose there were a witness of span w≤R−1. Raise a smallest index one unit at a time to obtain total 5C−1. This increases the tetrahedral sum and keeps span ≤R−1: raising the minimum cannot enlarge a positive integer span, and at equality the new span is only one. At the resulting mean μ=C−1/5, expand

    ∑F(u_i)=5F(μ)+(μ/2)∑(u_i−μ)²+(1/6)∑(u_i−μ)³.

The deviations have absolute value ≤R−1, so the putative value is at most

    5F(μ) + (3μ/5)(R−1)² + (R−1)³/5.

For the displayed tuple (A,A,A,B,B), the deviations are three copies of −2R/5 and two copies of 3R/5. Its value is therefore exactly

    N = 5F(μ) + (3μ/5)R² + R³/25.

Subtract the putative upper bound. Since μ=6R²/5+m and 2R−1≥R, the difference is at least 19R³/25−(R−1)³/5>0. This contradicts the original witness reaching N.

The obstruction separates an exact graph-carried constant from the remaining additive problem: the cut certifies how spread out a witness must be but does not force that a witness exists. For comparison, [Brady's theorem](https://arxiv.org/abs/1509.04316) concerns an eventual bound of seven positive cubic values under its hypotheses, not the five-term Pollock claim.

## Exact replay

```js

const F=u=>(u*u*u-u)/6n;
let tests=0;
for(let m=0n;m<10000n;m++){
 const C=270n*m*m+253n*m+59n,R=15n*m+7n;
 const A=C-6n*m-3n,B=C+9n*m+4n;
 const D=(71n*m*m+67n*m+16n)/2n;
 if(A<2n||B-A!==R||3n*A+2n*B!==5n*C-1n||
    3n*F(A)+2n*F(B)!==5n*F(C)+D||D<=0n||D>=C)
  throw Error("target family");
 // 125 times the exact gap between the witness and the generic
 // upper bound at index total 5C-1 and width R-1.
 const w=R-1n,mu5=5n*C-1n;
 if(15n*mu5*(R*R-w*w)+5n*R**3n-25n*w**3n<=0n)
  throw Error("width comparison");
 tests++;
}
const cross=[];
for(let i=0;i<3;i++)for(let j=3;j<5;j++)cross.push((1<<i)|(1<<j));
const neighbors=cross.map(i=>cross.filter(j=>!(i&j)));
const seen=new Set([cross[0]]),queue=[cross[0]];
for(const v of queue)for(const w of neighbors[cross.indexOf(v)])if(!seen.has(w)){seen.add(w);queue.push(w);}
if(neighbors.some(A=>A.length!==2)||seen.size!==6)throw Error("Petersen hexagon");
if(tests!==10000)throw Error("coverage");

console.log(tests);
```

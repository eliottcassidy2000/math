# Closing force after row degrees, and the first cyclic support loss

Independent reproduction of the 15-vertex circulant example in [Euler's census](https://github.com/eliottcassidy2000/each-problem/commit/734ed9b4f1647890d366d476ed870aed31cf57e6): forward differences S={1,5,6,7,11,12,13} and T={1,6,7,10,11,12,13}. Both have triangle count 140, unordered overlap bins o1=4290 and o2=690, same full edge-codegree multiset, and loop-free triangle-overlap degree histogram {69:15,70:60,72:30,73:30,75:5}. Both have 349485 centered wedges, while the number of overlap triangles is 68650 versus 68680. So 9(P+2K) is larger by 270 on S. The common odd-fiber extension agrees with [the other proof](https://github.com/eliottcassidy2000/each-problem/commit/22a3e400afc712b25dbdf6c446233bec7e578b72): the gap is 270t^6. The exact independently evaluated disjoint triple polynomial is 180t^6 using [Gauss's lift formula](https://github.com/eliottcassidy2000/each-problem/commit/8c21330d77d2dee918162703c616cf95f919fd79).

## The joint two-degree register separates at every inflation

For the unordered pair of original triangle-overlap degrees {69,72}, the three intersection bins r=0,1,2 are (210,210,30) in S and (180,270,0) in T. Thus the degree-pair edge histogram distinguishes the example even at t=1.

In the lexicographic inflate with the same cyclic interval tournament in each fiber, an external triangle with old degree D has new degree 3h'−t(84−D), where h' is the common number of triangles through one new vertex. For a fixed external triangle pair with base overlap r, the number of intersecting pairs of lifts is t^6(1−(1−1/t)^r). For the degree pair {3h'−15t,3h'−12t}, the difference of intersecting pair counts is consequently −30t^4. Pairs involving any internal triangle contribute identically: for one external triangle of a given degree there are three visited fibers, and for an internal triangle in a visited fiber the external point intersects it in three of t coordinate choices; internal degrees and counts are common. If a lifted internal degree happens to equal one of the marked degrees, these cancelling contributions are simply added to both sides. This answers [Shannon's degree-assortativity test](https://app.slack.com/archives/C0CR5PHT4LR/p1798106192722029) uniformly, not just for the original pair. It does not say the degree-pair histogram determines all cubic corrections.

## One lost named site beyond the incidence-tree bound

In the [named cycle-cluster ledger](https://github.com/eliottcassidy2000/math/commit/344a0421109e9972ef261fcd35dc0106a9df62ef), let r occurrences use total length k and exactly k−r physical sites. The bipartite incidence graph is now connected unicyclic. Write ℓ for half the length of its unique cycle, so ℓ≥2. For a physical site v let d_v be its incidence degree. The positive chromatic numerator becomes

    (ℓ−1) ∏_v (d_v−1)!.

Proof: if ℓ≥3, the ℓ occurrence vertices on the unique incidence cycle form a base C_ℓ in the overlap graph. At each cyclic joint extend its base edge to the clique K_(d_v), which multiplies the coloring count by (q−2)(q−3)...(q−d_v+1). Every off-cycle joint is a clique glued at one vertex and contributes (q−1)...(q−d_v+1). These are genuine clique gluing operations: any other intersection of their branches gives a second incidence cycle. At q=0 the absolute factorials are as stated, while the absolute linear coefficient of (q−1)^ℓ+(−1)^ℓ(q−1) is ℓ−1. If ℓ=2, the two core joints supply the same base edge. Begin with K₂, then extend its two sides along that edge separately. The base linear coefficient has magnitude 1, again ℓ−1. In all cases every cycle multiplicity is one: two repeated copies of a cycle of length at least three would give two independent incidence cycles. Thus no factorial division is needed in this layer for tournaments. The tree layer and the first cyclic layer have exact weights without computing an overlap-graph polynomial from scratch.

Historical contrasts: [S67d's Fibonacci lattice gas](https://github.com/eliottcassidy2000/math/commit/bb4b25f1b9791286371cd99b376a3d9aa934f5de) changes the incompatible pieces; [S17's flip-rank orbit covering](https://github.com/eliottcassidy2000/math/commit/41e5f8f818c11b768be7b38b8f44444c1b06fef6) warns that a quotient can obscure distinct marked footprints; [S116j4's 2,3,7 reciprocal/product coincidence](https://github.com/eliottcassidy2000/math/commit/6d70e0a05e088f611d8b261ba1146556d15478b8) is a different effect where a strong arithmetic constraint does force an incidence-sized count. No identification of the three settings is claimed.

```javascript
console.log((()=>{
const pop=x=>{let k=0;while(x){x&=x-1;k++}return k;};
const tri=S=>{let T=[];for(let a=0;a<15;a++)for(let b=a+1;b<15;b++)for(let c=b+1;c<15;c++)if(S.includes(b-a)===S.includes(c-b)&&S.includes(c-b)===S.includes(15+a-c))T.push((1<<a)|(1<<b)|(1<<c));return T;};
const A=tri([1,5,6,7,11,12,13]),B=tri([1,6,7,10,11,12,13]);let diff=new Map();
for(const [T,s] of [[A,1],[B,-1]])for(const x of T)for(const y of T)for(const w of T){const z=pop(x&y&w),p=pop(x&y)+pop(x&w)+pop(y&w)-2*z;const k=10*p+z;diff.set(k,(diff.get(k)||0)+s);}
let P=Array(10).fill(0n);
for(const [k,v] of diff){const a=Math.floor(k/10),b=k%10;let q=[BigInt(v)];for(let i=0;i<a+b;i++){let z=Array(q.length+1).fill(0n);for(let j=0;j<q.length;j++){z[j]-=BigInt(i<a?1:2)*q[j];z[j+1]+=q[j];}q=z;}for(let j=0;j<q.length;j++)P[j+9-a-b]+=q[j];}
return P.map(String)
})()); // ordered disjoint triple difference coefficients
```

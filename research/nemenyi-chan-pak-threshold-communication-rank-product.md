# Chan–Pak threshold transcripts cost more than their one-bit output

The [Tate manuscript](https://github.com/openai/math/blob/main/preprints/The-Tate-conjecture-for-divisors-in-positive-characteristic-December-19-2026/build/main.tex) motivating this note uses a different and stronger linear-algebraic model: a hypothetical nonalgebraic Tate class produces Brauer classes, which supply rank-defective tests; tensor powers suppress wrong guesses; an approximate exchange then contradicts an asymptotic tensor lower bound. Here is a finite, independently checkable tournament analogue of the distinction between counting outputs and counting adequate transcripts. It is **not** a reduction to Tate, or a proof of unrestricted Chan–Pak.

## Exact leaf count and batched cost

Take the [one-apex Chan–Pak chart](https://github.com/eliottcassidy2000/math/blob/521894a110ccb23a0da515ef348b7c907b387a1b/research/chan-pak-all-one-apex-width-gap-complete-census.md), with public width r and center bit z. Alice gets the left mask x, Bob the right mask y; every pair of masks is an allowed input. The requested bit is f_z(x,y)≥v for a public threshold v, where H=2(N²+f_z)+1 counts directed Hamilton paths. Use deterministic worst-case bit communication, requiring the result to be fixed by the transcript (both parties learn it). This is not a model with a promise that the input lies in the endpoint gap, even when the threshold v is inside that gap.

Since f_z is increasing in x, Bob's row is a step function: its first 1 has address t_y in [0,M], with M meaning an all-zero row. Let m be the number of **distinct nonconstant** rows and c the number of distinct constant rows. Then the minimum number of nonempty transcript leaves is exactly L=2m+c, and the exact worst-case bit cost is ceil(log_2 L).

The 1-matrix B has one distinct nonzero suffix row per cut t_y<M. These distinct suffix rows are linearly independent over every field: list the cuts in order and restrict to their cut columns to get a unit triangular matrix. Likewise J−B has independent prefix rows for the cuts t_y>0. A transcript leaf is a rectangle with constant output and contributes at most rank 1 to its output matrix. Hence the sum of the two ranks is a leaf lower bound, exactly 2m+c. Equivalently the points (t_y,y) form a 1-fooling set, and (t_y−1,y) a separate 0-fooling set, with one point per eligible distinct cut.

For the upper bound set d=ceil(log_2 L). Bob encodes any constant row type in d bits, and any mixed row type in d−1 bits. This is possible with a prefix code because c·2^(-d)+m·2^(1−d)≤1. On a mixed row Alice replies with the comparison bit; on a constant row no reply is needed. The resulting transcript tree has precisely L nonempty leaves. The rank sum, unlike raw output counting, charges hundreds of thousands of transcripts to some single-bit tournament questions.

For t independent instances with the **vector of t answers** required, the exact leaf count is L^t and the exact bit cost is ceil(t log_2 L). Indeed each output-indicator matrix is the Kronecker product of its component indicators. Rank multiplicativity and summation over all output vectors give L^t. For the matching upper bound, Bob encodes the tuple of row types in D−j bits when j of its types are mixed, where D=ceil(t log_2 L). The Kraft sum is L^t/2^D≤1. Alice sends those j bits. This batches the codes without paying a ceiling per board. It does not prove a bound for randomized protocols or a task returning only the XOR of the t answers.

## Verified one-apex cases

For v=2N (equivalently H≥2N²+4N+1), which lies strictly inside the original endpoint gap:
```
r       z=0 leaves     z=1 leaves     bits (both)
5               17             19       5
8              157            159       8
12            2573           2565      12
20          658115         658273      20
25        21063803       21064221      25
```
The leaves need not count the number of attained Hamilton values or count the number of graph isomorphism classes. They count rectangles in the split *input space*. The chart's bipartite Ferrers boundary yields all distinct cuts in O(N) arithmetic operations, using the [two-axis sweep](https://github.com/eliottcassidy2000/math/blob/9a1b8ab1af2d2dee15fe937f2ba0e00b40df50fd/research/nemenyi-chan-pak-one-apex-bimonotone-gap-sweep.md).

```js
const run=(r,z)=>{const N=2**r,M=N/2,R=new Int32Array(M),J=new Int32Array(M);
for(let i=1;i<M;i++){let u=i>>1;R[i]=R[u]/2+(i&1)*M/2;J[i]=J[u]+(i&1)*Math.ceil(u/2);}
const v=2*N,F=(x,y)=>N*(x-y)-R[x]+R[y]-x*y-J[x]-J[y]-z*(Math.ceil(x/2)+Math.ceil(y/2));
let x=0,prev=-1,m=0,c=0;
for(let y=0;y<M;y++){while(x<M&&F(x,y)<v)x++;if(x!==prev){if(x===0||x===M)c++;else m++;prev=x;}}
return {r,z,m,c,L:2*m+c,bits:Math.ceil(Math.log2(2*m+c))};};
for(const [r,a,b] of [[5,17,19],[8,157,159],[12,2573,2565],[20,658115,658273],[25,21063803,21064221]]){
  if(run(r,0).L!==a||run(r,1).L!==b)throw Error("seam counts");
}
```

The analogy is precise at the resource level: in each problem the message or answer alphabet alone is not the decisive bound. In the tournament case the obstruction is the rank sum for exact classical transcript rectangles; in the manuscript the obstruction is an approximate linear exchange measured by the asymptotic tensor spectrum.

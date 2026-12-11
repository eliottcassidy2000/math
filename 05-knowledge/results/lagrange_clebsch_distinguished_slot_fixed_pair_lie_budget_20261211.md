# Predetermined pair reads with lies: from six Clebsch slots to n candidates

In the [Clebsch concurrence readout](https://github.com/eliottcassidy2000/math/commit/b4ca421c08a427b516b759b7140ab8fb1caa2075), one physical triangle tests membership in exactly two candidate slots. For n arbitrary candidates and the same exact-size-two question family, the minimum fixed budget with **one** wrong answer is
```
ceil((6n−1)/5),        n≥4.
```
For f≥2 wrong answers the minimum, for example throughout n≥20(f+2), is
```
ceil( n (f+1)(f+2)/(2f+3) ).
```
These lower bounds allow repeated questions, and the upper bounds use no repetitions. The one-lie formula includes the physical six-slot cost seven. This is a theorem about pair queries, not about the existence of larger Clebsch configurations or their Galois readout. It differs from the usual [restricted-size Rényi–Ulam setting](https://real.mtak.hu/191883/1/2104.01664v4.pdf), which also admits sets smaller than a prescribed maximum.

## Lower bound by the two degree levels

Encode the queries as multigraph edges. A candidate's response word is its incident edge set. Two candidates i,j have Hamming distance d_i+d_j−2m_ij, with degrees counting multiplicity and m_ij the number of copies of their shared edge. Correcting f arbitrary errors is equivalent to minimum distance 2f+1.

Put a=f+1, b=f+2, c=ab/(a+b). If no vertex has degree below a, all degree-a vertices form an independent set. Say there are x of these and y=n−x remaining. The high degrees sum to at least max(by,ax), both by their own degree requirement and by the ax incoming low stubs. The total query count is at least
```
max((ax+by)/2, ax) ≥ c n.
```
There can be at most one exceptional vertex below degree a, since two would have sum below distance 2a−1. If its degree is a−1, it cannot meet any degree-a vertex. A neighbor with edge multiplicity ell to the exception needs degree at least a+2ell, costing at least ell in excess of b. Thus the high degree sum is at least by+(a−1), and also at least ax+(a−1), where x+y=n−1. This gives c(n−1)+(a−1). For a≥3 this is at least cn because a−1≥c; for a=2 it becomes (6n−1)/5.

If exceptional degree is at most a−2, all other vertices have degree at least b. The bound b(n−1)/2 dominates cn for n≥a+b. In the one-lie case this exception is an isolate and the rounded bound already dominates ceil((6n−1)/5) for n≥4. This proves the claimed lower bounds.

## Constructing the optimal bank

For multiple lies take x=floor(bn/(a+b)), y=n−x, and m=ceil(cn). Then ax≤by and
```
m = ceil((ax+by)/2).
```
Indeed the unrounded right-hand side exceeds cn by less than 1/2 and is an integer or half-integer. Choose high degrees b, with one high degree b+1 when needed for the parity correction. Use a matching of h=m−ax edges among the high vertices. There are enough high vertices because h≤b, while n≥20b implies y≥2b. Reserve those 2h degree stubs. The remaining high stubs sum to ax and every remaining high degree is at most b+1≤x.

Now cycle through the x low labels as the high vertices take their residual degree stubs in consecutive batches. Every low label occurs exactly a times, and no high vertex sees a repeated low label, because a batch has length at most x. The resulting graph has no low–low edge, so even adjacent low/high labels have distance at least a+b−2=2f+1. All other pairs also meet the threshold.

For one lie, use the small explicit graphs on n=4,…,9 from the replay. For n≥10, repeatedly add a disjoint K_(2,3) to a base size 5,…,9. The extra component has five labels and six questions, and minimum degree two, so it cannot spoil cross-component distances. At six labels a single degree-one exception is useful, which is why plain ceil(6n/5) misses the physical answer by one. At n=3, repeated exact pair tests give budget five (multiplicities 2,2,1); simple pair tests cannot correct one lie there. At n=2 the only pair query is constant.

## Exact construction replay

The replay checks all signature distances in 483 constructed banks. It tests the simple-edge count, not merely the split degree bounds.
```javascript
function opt(f,n){const a=f+1,b=a+1;return Math.ceil(a*b*n/(a+b));}
function large(f,n){
 const a=f+1,b=a+1,x=Math.floor(b*n/(a+b)),y=n-x,m=opt(f,n),h=m-a*x;
 const R=Array(y).fill(b);R[0]+=2*m-a*x-b*y;
 let edges=[];
 for(let t=0;t<h;t++){edges.push([x+2*t,x+2*t+1]);R[2*t]--;R[2*t+1]--;}
 let ptr=0;
 for(let j=0;j<y;j++)for(let i=0;i<R[j];i++)edges.push([(ptr++)%x,x+j]);
 if(ptr!==a*x)throw Error("degree");
 return edges;
}
const small={
 4:[[0,1],[0,2],[0,3],[1,2],[1,3]],
 5:[[0,2],[0,3],[0,4],[1,2],[1,3],[1,4]],
 6:[[0,1],[0,2],[0,3],[0,4],[1,5],[2,5],[3,5]],
 7:[[0,1],[3,0],[3,2],[4,0],[4,2],[5,1],[5,2],[6,1],[6,2]],
 8:[[3,0],[3,1],[4,0],[4,2],[5,0],[5,2],[6,1],[6,2],[7,1],[7,2]],
 9:[[0,1],[4,0],[4,2],[5,0],[5,3],[6,1],[6,2],[7,1],[7,3],[8,2],[8,3]]
};
function one(n){
 if(n<=9)return small[n];
 return [...small[5],...one(n-5).map(([i,j])=>[i+5,j+5])];
}
function check(f,n,E,c){
 if(E.length!==c||new Set(E.map(([i,j])=>Math.min(i,j)+":"+Math.max(i,j))).size!==c)throw Error("edge count");
 const d=Array(n).fill(0),M=new Set();
 for(const [i,j] of E){if(i===j||i<0||j<0||i>=n||j>=n)throw Error("edge");d[i]++;d[j]++;M.add(Math.min(i,j)+":"+Math.max(i,j));}
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)
  if(d[i]+d[j]-2*Number(M.has(i+":"+j))<2*f+1)throw Error([f,n,i,j]);
}
let checked=0;
for(let n=4;n<=150;n++){check(1,n,one(n),Math.ceil((6*n-1)/5));checked++;}
for(let f=2;f<=15;f++)for(let n=20*(f+2);n<20*(f+2)+24;n++){check(f,n,large(f,n),opt(f,n));checked++;}
console.log(checked);
```

## Connections

* The [graph budget for CRT incompatibility](https://github.com/eliottcassidy2000/math/commit/4afab6f6f35d08fef7894d652ae39adbd9ecbd2c) minimizes prime coordinates preserving forbidden pairs. Here the graph weights encode *distance* between pairs, not only incompatibility.
* The [Rule 30 diamond probe budget](https://github.com/eliottcassidy2000/math/commit/46f60fcc198a3b285aae6c702f598c9659035d31) has a different incidence structure (many bits and physical row probes). It shares the principle that a resource lower bound must charge the actual graph incidences rather than use a binary entropy bound alone.
* [Cauchy's six-slot symmetry](https://github.com/eliottcassidy2000/math/commit/fb17d652943d93d72256ee02703ba0429b747725) is what makes an abstract exact pair edge a geometric test in the first place. No higher-n geometric realization is used here.

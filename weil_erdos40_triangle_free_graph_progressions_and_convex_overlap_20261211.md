# Erdős #40: triangle-free vertex cover lives inside simultaneous Sidon cleaning

Let A have at most two unordered representations per sum, including diagonals. By [the centered gap-core argument](https://github.com/eliottcassidy2000/math/commit/a54cf4152ed639a0786792edbf82850fd76e0d15), one deletion set makes every gap core Sidon iff it meets every four-term progression. [Euler's degree-two quarter bound](https://app.slack.com/archives/C0CR5PHT4LR/p1796964055203099) and [the doubled-edge classification](https://app.slack.com/archives/C0CR5PHT4LR/p1796964138212989) concern the structure of that deletion problem. Here is an exact realization in the other direction, and an additional span-sensitive restriction. Neither improves the unrestricted 7n/22 guarantee or solves the infinite problem.

## 1. Every triangle-free graph is an endpoint-incidence model

Given a simple graph G, label vertex i by 3e_i. For each edge ij add the two labels 2e_i+e_j and e_i+2e_j. Read the vectors as nonnegative base-eight integers, so no carry can occur in any two-label sum. There are exactly |V|+2|E| labels. The four points on an edge's coordinate pair form a progression.

**Sum cap.** Group a prospective sum by support, the coordinates with positive coefficients.

* On one or two coordinates, only vertex labels and possibly that edge's four equally spaced labels contribute. The cap is at most two.
* On three coordinates an endpoint-plus-interior representation must have a unique coefficient 3 marking the endpoint. An interior-plus-interior representation must use two adjacent edges, with unique shared center if the graph is triangle-free; its coefficients at the other vertices fix both terms. Both kinds could coexist only if the shared center contributes 3 and its two neighbors are adjacent, i.e. a triangle.
* On four coordinates, each representation is a perfect pairing of the two coefficient-1 coordinates with the two coefficient-2 coordinates, so there are at most two. No sum has larger support.

Conversely, on a triangle the vector with coefficient 2 at its three vertices has three representations: choose each vertex as the shared center of the two edge interiors. Thus this encoding has the cap **if and only if G is triangle-free**.

**No unintended progressions.** For a nonconstant 3AP with midpoint y, both endpoint labels have support contained in that of y, since their sum is 2y. A vertex label cannot be the midpoint. If y is an interior label, the three labels are on its one edge. In a four-term progression its two consecutive triples share an interior label, so the whole progression lies on that same edge. Thus the four-term progressions are exactly the prescribed ones. Their overlap graph is the line graph of G, with single overlaps, and each interior label really is private.

**Exact transversal.** Deleting a vertex label meets every incident edge progression. Each interior deletion can be replaced by an endpoint of its one edge without increasing the cost. Hence the optimal simultaneous deletion number is exactly τ(G). In particular the decision form of simultaneous gap-core Sidon cleaning is NP-complete, even restricted to cap-two sets with edge-private interiors and intersections of size at most one. To see hardness without needing a specialized graph result, start from [Karp's vertex-cover problem](https://www2.seas.gwu.edu/~simhaweb/champalg/tsp/papers/KarpOriginal.pdf) and replace each edge by a path of length three through two private vertices. The graph is triangle-free. For a fixed selected set S of original vertices, a path needs one new cover vertex if an endpoint is selected and two otherwise. The transformed optimum is |E|+τ(G): pay one per edge plus |S| and one per uncovered edge, and those latter costs minimize to τ(G) by augmenting S one uncovered edge at a time. The integer encoding uses linear bit length per label and polynomially many labels. Membership in NP follows by checking the proposed deletion set and enumerating all 4APs (and checking the cap if it is part of the instance definition). This is about exact minimization, not the universal approximation bound.

For bipartite G, the vertex labels on one shore can be moved together far to the right by adding T to each basis value on that shore, with T greater than the total possible lower-digit sum. Equality of sums still forces equality of the digit vector, and the same vector has the same shore weight. All progression steps can then be as close to one third of the diameter as desired. This lets graph structure and geometric span be varied separately.

## 2. A convex certificate gives more than the two extrema

For any nonempty subfamily F of the 4APs, mark endpoints with +1 and interiors with −1, with multiplicity; let μ be the resulting signed measure on [l,r] of diameter D. Interiors are unique under the cap, so the negative part consists of u distinct integers of weight one. The positive part has the same mass u and the same first moment. The hinge at t gives an exact identity:
```
∫(x−t)_+ dμ(x) = Σ_(a,d in F) max(0,min(t−a,d,a+3d−t)).
```
Each gadget is the trapezoid of height d on the central segment. At t∈[l,r] the sum is bounded above by u(t−l)(r−t)/D: the positive hinge integral is bounded by its endpoint chord, the negative one is at least that of its mean by convexity, and maximizing their difference over the common mean gives the formula.

Squaring about the midpoint yields the exact sum 4Σd². All positive contributions are at most uD²/4; for the u distinct negative integer points the squared deviations sum to at least u(u²−1)/12. The latter follows from the pairwise variance identity and ordered spacings of at least one. Thus
```
4 Σ d² ≤ uD²/4 − u(u²−1)/12.
```
In the degree-two overlap model let b be the number of shared points, t the number shared specifically between endpoints, and s=|F|. Counting the uncanceled interiors gives u=2s−b+t and t≤2s−b. In particular the ordinary 2s−2 edge cap is accompanied by
```
2s−b ≥ ceil(8 Σ d² / D²).
```
This can improve the graph-only limit on dense overlap even though the unrestricted quarter bound is sharp in its own class. For the eight-edge path encoded with two far-separated shores, the span term alone forces deficit ≥8 (actual deficit 9), rather than just ≥2. In any separating cut, these bounds can be applied on the induced progression components with their *own* diameters. No claim is made that the result uniformly improves the worst-case transversal constant.

## Archive draws and reproducibility

* [Unordered Sidon collisions](https://github.com/eliottcassidy2000/math/commit/392759e062f4c3c824dce3d23ef55aec96d12b93) distinguishes a true unordered obstruction from two ordered presentations. The support-four count above likewise counts pairings, not arrangements.
* [Pollock fixed-moment cards](https://github.com/eliottcassidy2000/math/commit/51dd95e7b6fd78d25ac2a8b6690334fec5228d47) retain a squared-radius moment under matched affine statistics. Here the signed first moments cancel, exposing a positive second moment.
* [Word-stratified Hall arrivals](https://github.com/eliottcassidy2000/math/commit/2cba7c8913bd7820dadb8d48e381fd24a1911b80) preserve owner incidences before making a covering argument. Here the distinction between vertex-owned and edge-private points is what gives the exact cover transfer.

Graph encoding tested on all 1,024 labeled graphs of order five, including 388 triangle-free ones. Hinge and square bounds checked on 11,131 nonempty progression subfamilies from 49,170 cap-two subsets of {0,…,17}; no strict span upgrade occurred in that limited interval. The encoded long path is a separate strict example.

```javascript
function construct(n,Es,parts=null){
 const B=Array.from({length:n},(_,i)=>8**i);
 const T=8**(n+2),V=B.map((x,i)=>x+(parts?T*parts[i]:0));
 const A=V.map(x=>3*x),Q=[];
 for(const [i,j] of Es){const x=V[i],y=V[j],a=Math.min(x,y),b=Math.max(x,y);A.push(2*x+y,x+2*y);Q.push([3*a,b-a]);}
 return {A:A.sort((x,y)=>x-y),Q};
}
function checkGraphs(n){
 const K=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)K.push([i,j]);
 let triangleFree=0;
 for(let m=0;m<(1<<K.length);m++){
  const Es=K.filter((_,k)=>(m>>k)&1), E=new Set(Es.map(String));
  const tri=Es.some(([i,j])=>Array.from({length:n-j-1},(_,k)=>j+1+k).some(k=>E.has([i,k].toString())&&E.has([j,k].toString())));
  const {A,Q}=construct(n,Es),S=new Set(A),U=new Map(),found=[];
  for(let i=0;i<A.length;i++)for(let j=i;j<A.length;j++){
   const x=A[i],y=A[j],r=x+y;
   U.set(r,(U.get(r)??0)+1);
   if(j>i&&S.has(2*y-x)&&S.has(3*y-2*x))found.push([x,y-x].toString());
  }
  if(tri!==[...U.values()].some(k=>k>2))throw Error("triangle equivalence");
  if(found.sort().join(";")!==Q.map(String).sort().join(";"))throw Error("AP list");
  triangleFree+=!tri;
 }
 return [(1<<K.length),triangleFree];
}
console.log(checkGraphs(5));
const {A,Q}=construct(9,Array.from({length:8},(_,i)=>[i,i+1]),Array.from({length:9},(_,i)=>i%2));
const D=A.at(-1)-A[0],SS=Q.reduce((s,[,d])=>s+d*d,0);
if(Math.ceil(8*SS/(D*D))!==8)throw Error("long path");
function assess(F) {
 const I=new Map(),E=new Map();let H=0,l=Infinity,r=-Infinity;
 for(const [a,d] of F) {
   for(const x of [a+d,a+2*d])I.set(x,(I.get(x)??0)+1);
   for(const x of [a,a+3*d])E.set(x,(E.get(x)??0)+1);
   H+=d*d;l=Math.min(l,a);r=Math.max(r,a+3*d);
 }
 const S=[...new Set([...I.keys(),...E.keys()])];
 const u=S.filter(x=>I.has(x)&&!E.has(x)).length, D=r-l;
 if([...I.values()].some(x=>x>1))throw Error("interior overlap");
 if(48*H>3*u*D*D-u*(u*u-1))throw Error("variance bound");
 for(let t=l;t<=r;t++){
  const g=F.reduce((s,[a,d])=>s+Math.max(0,Math.min(t-a,d,a+3*d-t)),0);
  const h=S.reduce((s,x)=>s+((E.get(x)??0)-(I.get(x)??0))*Math.max(0,x-t),0);
  if(g!==h||g*D>u*(r-t)*(t-l))throw Error("hinge bound");
 }
 let deg2=true,b=0,t=0;
 for(const x of S){const z=(I.get(x)??0)+(E.get(x)??0);if(z>2)deg2=false;if(z===2)b++;if(E.get(x)===2)t++}
 if(deg2&&(2*F.length-b<2||u!==2*F.length-b+t))throw Error("defect");
 return {H,D,u,deg2,b,t,q:Math.ceil(8*H/(D*D))};
}
const n=18,X=Array.from({length:n},(_,x)=>x),ap=[];
for(let a=0;a<n;a++)for(let d=1;a+3*d<n;d++)ap.push([a,d,[0,1,2,3].reduce((s,j)=>s|(1<<(a+j*d)),0)]);
let sets=0,families=0,upgrades=0,witness=null,max=0;const U=new Int8Array(2*n),A=[];
function scan(j,M){
 if(j<n){
  scan(j+1,M);
  const S=[2*j,...A.map(y=>y+j)];if(S.some(s=>U[s]===2))return;
  for(const s of S)U[s]++;A.push(j);
  scan(j+1,M|(1<<j));A.pop();for(const s of S)U[s]--;return;
 }
 sets++;
 const F=ap.filter(x=>(M&x[2])===x[2]);if(!F.length)return;
 for(let m=1;m<(1<<F.length);m++){
  const B=F.filter((_,i)=>(m>>i)&1).map(x=>x.slice(0,2));
  const z=assess(B);families++;
  if(z.deg2&&z.q>2){upgrades++;if(z.q>max){max=z.q;witness=[...A,B,z];}}
 }
}
scan(0,0);console.log({sets,families,upgrades,witness});
```

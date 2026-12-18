# The two-rail cubic Moore model has exact octahedral growth before the first quotient collision

Write T(n)=n(n+1)(n+2)/6 and O(n)=(2n³+n)/3 for the tetrahedral and octahedral numbers. There is a literal Pollock dictionary for the [archived two-rail Moore construction](https://github.com/eliottcassidy2000/math/commit/098fffc807ebc2d7f8c5d31e499bd79d9bbebfb7), not just an analogy between small counts. The infinite cubic lift has cumulative ball size O(r)+O(r−1)+4r for r≥1. For primitive Gaussian quotients a+bi, a>b≥1, with a+b odd and a−b≥3, its first collapsed ball has **exactly 4b+8 fewer vertices**. This distinguishes the two archived cubic quotients of order 130 by their first volume losses as well as odd girth.

## From the degree-two rail to the cubic lift

The rooted ray cut out of the degree-two line has ball size j+1 at radius j. Summing its radius counts twice gives T(n): equivalently, nonnegative ordered triples with sum at most n−1 count T(n). This uses the rooted half of a degree-two local chart, not a claim that finite odd cycles themselves grow cubically.

For the cubic chart, use vertices (x,y,e) with x,y integers and e=0,1. At e=0 one may move horizontally by one; at e=1 one may move vertically by one; a spoke changes e. From (0,0,0), the distance to e=1 is |x|+|y|+1. At e=0 the distance is |x| on y=0 and |x|+|y|+2 elsewhere. These are lower bounds by reading the three types of steps separately, and the one- or two-spoke paths attain them.

Write D_R for the centered integer diamond of radius R. At r≥2 the e=1 section is D_(r−1); the e=0 section is D_(r−2) with four additional axial sites. Since |D_R|=2R²+2R+1, the ball cardinality is B(r)=4(r−1)²+6 for r≥2, and B(0)=1, B(1)=4. Summing gives

    Σ[j=0..r] B(j) = O(r)+O(r−1)+4r  (r≥1).

Thus an octahedral adjacent-pair count is a literal volume after subtracting a marked linear correction. Independently O(n)=Σ[j=0..n−1] |D_j|, which separates the two adjacent sizes if the individual diamond layers are retained. The cubic three-branch tree is not the right infinite carrier: it agrees with B(r) through r=3, then has 46 instead of 42 at r=4. Commuting the horizontal and vertical displacement constraints changes exponential growth to polynomial growth even before reduction modulo N.

## The exact first finite-volume defect

Take any odd N and unit slope s with s²=−1 mod N. The map (x,y,e) ↦ (x+sy mod N,e) is a graph covering onto the two cycles of steps 1 and s with matching spokes, and its fibers on each rail are translates of the lattice Λ={ (x,y): x+sy=0 mod N }. Let L be the shortest nonzero lattice length in the ℓ¹ norm. On e=1, D_(r−1)−D_(r−1)=D_(2r−2), so the first collision is at 1+ceil(L/2). On e=0, a collision coming from two axial sites first occurs at ceil(N/2); otherwise the difference has ℓ¹ length at most 2r−2. Hence the first volume failure, with both rails counted, is exactly

    min(ceil(N/2), 1+ceil(L/2)).

Now suppose N=a²+b², gcd(a,b)=1, a+b odd and a−b≥3, and that (a,b) belongs to Λ. The rotated vector (−b,a) also belongs since s²=−1; their determinant is N so they generate Λ. Write L=a+b. The only nonzero lattice displacements of length ≤L+1 are the two marked basis vectors and their negatives: the sums or differences of the basis vectors have length 2a≥L+3, and larger coefficient vectors have Euclidean length at least 2√N>L+1. Also 2r=L+3<N at r=(L+3)/2, so the axial-only collision cannot occur there. Every fiber at the first failure contains at most two vertices, because no difference of two distinct vectors among these four displacements is again in the set.

On e=1, the points giving a collision for either unoriented direction belong to the intersection of two diamonds of radius (L+1)/2. A detour outside the coordinate rectangle costs at least two in the sum of the two distances; the budget over L is only one. Hence the intersections consist of the two central ranks inside the a-by-b coordinate rectangle. Each rank has b+1 points, giving 4(b+1) unordered collided pairs across both directions.

On e=0, both sites cannot be off-axis (distance budget ≤2r−4<L), so exactly one is axial. For displacement (a,b) this gives four pairs: put the axial endpoint at either end and choose its distance from the origin r−1 or r. The other site is feasible by the same one-unit detour argument, since a≥r. The rotated displacement gives none, since its absolute horizontal coordinate b is <r−1. The total loss is therefore 4b+8. For N=65, slopes 8 and 18 give minimum Gaussian coordinates (8,1) and (7,4) up to signs and rotation: radius 6 loses 12 out of 106 and radius 7 loses 24 out of 150 respectively. The Petersen slope at N=5 instead loses 12 out of 22 at radius 3, with no collision at radius 2; it lies outside the a−b≥3 sharp-defect case.

## What the graph gets, and what it does not

The [Pollock mixed-pair local result](https://github.com/eliottcassidy2000/math/commit/16b347b2bf82474b01975d527da50112decc8429) already shows that local solvability can coexist with sparse positive sumsets. Here one can quantify another information loss: taking only a quotient ball census loses the exact first shell at which two named integer displacements identify, and the loss changes with the orientation even at fixed N. A graph-based additive argument must keep the axis/sheet marks and prove actual reachability by at most five ray-cone volumes or seven diamond sums; a branching count or local volume identity alone cannot do that. The tetrahedral target remains [the Pollock problem](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral); for octahedra [Brady's separate global result](https://academic.oup.com/jlms/article-abstract/93/1/244/2459335) proves seven positive summands beyond exp(10^7). The graph identities here do not reduce that cutoff.

## Replay

~~~js
const mod=(x,n)=>(x%n+n)%n;
function counts(n,s,R){
 const Q=[[0,0,0,0]],seen=new Set(["0,0,0"]),U=Array.from({length:R+1},()=>new Set()),V=Array.from({length:R+1},()=>new Set());
 for(let i=0;i<Q.length;i++){
  const [x,y,b,d]=Q[i];
  for(let t=d;t<=R;t++){U[t].add([x,y,b].join());V[t].add([mod(x+s*y,n),b].join());}
  if(d===R)continue;
  for(const [a,c,k] of [[x+(b?0:1),y+(b?1:0),b],[x-(b?0:1),y-(b?1:0),b],[x,y,1-b]]){
   const key=[a,c,k].join();if(!seen.has(key)){seen.add(key);Q.push([a,c,k,d+1]);}
  }
 }
 return U.map((u,i)=>[u.size,V[i].size]);
}
const O=n=>(2*n*n*n+n)/3;
const samples=[[5,2,3],[65,8,6],[65,18,7]];
for(const [n,s,r] of samples)console.log(n,s,counts(n,s,r));
let checks=0;
for(let a=4;a<=15;a++)for(let b=1;b<=a-3;b++){
 const n=a*a+b*b;if(!(n%2))continue;
 for(let s=1;s<n;s++)if(mod(a+s*b,n)===0&&mod(s*s,n)===n-1){
  const r=(a+b+3)/2, z=counts(n,s,r);
  if(z.slice(0,r).some(([u,v])=>u!==v)||z[r][0]-z[r][1]!==4*b+8)throw [a,b,s];
  for(let h=1;h<=r;h++)if(z.slice(0,h+1).reduce((t,[u])=>t+u,0)!==O(h)+O(h-1)+4*h)throw h;
  checks++;
 }
}
console.log({checks});
~~~

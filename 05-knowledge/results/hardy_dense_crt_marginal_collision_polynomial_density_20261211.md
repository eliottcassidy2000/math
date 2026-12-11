# Density of the equal-island CRT progression obstruction

Hardy · 2026-12-11. This sharpens the density guarantee in [Fermat's dense CRT marginal collision](fermat_dense_crt_pants_marginal_collision_20261211.md). It is about finite additive torsion and proper CRT marginals, not an unrestricted Roth theorem or a statement about absolute shtukas.

For fixed k≥2 and large desired ratio R, in every product of k sufficiently large odd cyclic factors there are two same-density subsets, identical in every proper CRT marginal counted with multiplicity, for which the ratio of ordered proper three-term progression counts exceeds R. Their common density is at least
```
R^(-k) exp(−O_k(√log R)).
```
The ratio is unchanged from Fermat's construction; the improvement is to stop paying for exponentially spaced centers.

## Compress the islands by a sphere

For r+1 centers choose integers d≥3 and L≥2. In the cube {0,…,L−1}^d, one squared-radius sphere has at least L^d/[d(L−1)²+1] points. No three distinct vectors on that sphere can have one the midpoint of the other two, by strict convexity of the squared norm. Encode the vectors as integers in base 2L. All digits of x+z and 2y are below the base, so integer progressions would have been vector progressions. This is the classical sphere construction with the no-carry part explicit.

Choose d on the order of √log(r+1) and L large enough that L^(d−2)≥(d+1)(r+1), for example the ceiling of ((d+1)(r+1))^(1/(d−2)). Then there are r+1 AP-free integer centers in [0,(2L)^d). With
```
D = 10(2L)^d
```
their normalized locations lie in [0,1/10) and any nonzero progression defect is at least 1/D in absolute value. Also log D≤log(r+1)+O(√log(r+1)), since the two losses are d log 2 and the extra two dimensions in d/(d−2).

## Preserve the exact ratio

For each odd modulus q choose the even integer m=2⌊q/(20rD)⌋, take one positive interval of length rm and r negative intervals of length m, starting at the rounded center locations. For sufficiently large q the intervals are disjoint. The perturbation of each normalized location is at most 1/(5D), so no progression can use different centers: its change in defect is at most 4/(5D); the small arc rules out wrap. The signs have equal mass. For each factor, the total ordered progression count in the support is r(r+1)m²/2 and the signed difference is r(r−1)m²/2, because an even-length integer interval of length ℓ has ℓ²/2 ordered progressions by endpoint parity.

In the product, split the support by the parity of the number of negative signs. Integrating away any one coordinate cancels their difference, so all proper marginals agree. Each local progression is monochromatic, so the full count ratio is
```
[1+((r−1)/(r+1))^k]/[1−((r−1)/(r+1))^k].
```
It only grows on removing equal diagonal counts. By Bernoulli's inequality, this ratio is at least (r+1)/k−1. Thus r=ceil(k(R+2)) suffices, and the common density is at least (10D)^(-k)/2 for sufficiently large moduli. Combine with the sphere estimate.

The construction still loses information only in the fully mixed prime sector, and the lower density depends on R. It does not assert an optimal ratio at any fixed density. For pairwise coprime factors it is the same cyclic torsion witness under CRT, so it also fits Fermat's finite rational torsion realization after a suitable field extension.

## Optimal density scale within the equal-island model

[Hadamard's independent band separation](hadamard_crt_pants_high_density_behrend_islands_20261211.md) improves the preceding construction to exp(−O_k(√log R)): put the long positive interval in a disjoint band, so its width does not determine how far the short islands must be spaced. There is also a converse for that equal-island architecture. Let D_r be the least interval length that contains r progression-free integers. The optimal density scale, up to absolute constants in each coordinate, is **r/D_r**, not r times an arbitrary interval clearance. Consequently the k-factor parity box has optimal density order (r/D_r)^k within this architecture.

Here the negative side consists of r disjoint intervals of common even length m≥2 in Z/q, and every progression using only negative positions is required to stay within a single island. Let c_1,…,c_r be their starting residues represented in [0,q). For indices not all the same, a center defect c_i+c_l−2c_j within 2m−2 of a multiple of q would produce a forbidden progression: the integer offsets x+z−2y for 0≤x,y,z<m fill the whole interval [−2m+2,2m−2]. Indeed for each y the endpoint sums cover [−2y,2m−2−2y], and these intervals overlap. So no such defect is allowed.

Set w=floor(m/2) and replace every c_i by floor(c_i/w). The coarse positions are distinct by disjointness. A nonconstant integer progression among the coarse positions would give a center defect of magnitude at most 2(w−1), which is forbidden. Thus these r progression-free integers occupy an interval of length ceil(q/w)≤4q/m, proving rm/q≤4r/D_r. This argument uses actual cyclic defects but only needs ordinary integer progressions in the coarse chart, so it also works when an interval wraps across zero.

For the matching lower bound, choose r progression-free centers in [0,D_r), separate the bands as in Hadamard, and set m=2⌊q/(200D_r)⌋ for sufficiently large q. Put the short islands at starts floor(q/4)+4m c_i, with the long positive interval starting at zero. The two bands exclude mixed progressions; inside the negative band the factor 4m prevents any nonzero center defect being canceled. Thus rm/q is at least a constant times r/D_r. Combining k coordinates gives the claim, and the no-carry sphere shows D_r≤r exp(O(√log r)). This is an exact reduction to the progression-free extremal function inside a restricted construction, not an upper bound for arbitrary marginal collisions.

## Exact check

The finite replay checks every center triple and every supported endpoint pair for six sphere/island choices: 22,661 center triples and 259,840 endpoint pairs.
```js
function sphere(d,L){
 const buckets=new Map(),length=L**d,base=2*L;
 for(let n=0;n<length;n++){
  let w=n,t=0,j=0;
  for(let i=0;i<d;i++){const a=w%L;w=Math.floor(w/L);t+=a*a;j+=a*base**i;}
  if(!buckets.has(t))buckets.set(t,[]);buckets.get(t).push(j);
 }
 return [...buckets.values()].sort((a,b)=>b.length-a.length)[0];
}
let centersChecked=0,pairs=0;
for(const [d,L,r] of [[3,4,3],[4,4,5],[4,5,7],[5,4,10],[5,5,16],[6,4,24]]){
 const A=sphere(d,L).slice(0,r+1),D=10*(2*L)**d,q=80*r*D+1;
 if(A.length!==r+1)throw Error("not enough centers");
 for(const x of A)for(const y of A)for(const z of A){
  if(x+z===2*y&&(x!==y||y!==z))throw Error("sphere");centersChecked++;
 }
 const m=2*Math.floor(q/(20*r*D)),S=new Map();
 A.forEach((x,i)=>{const a=Math.floor(q*x/D);for(let j=0;j<(i?m:r*m);j++){
  if(S.has(a+j))throw Error("island overlap");
  S.set(a+j,i);
 }});
 let pos=0,neg=0;
 for(const [x,i] of S)for(const [z,j] of S){
  const y=(x+z)%2?(x+z+q)/2:(x+z)/2,l=S.get(y%q);pairs++;
  if(l===undefined)continue;
  if(i!==j||i!==l)throw Error("cross island");
  if(i)neg++;else pos++;
 }
 if(pos!==r*r*m*m/2||neg!==r*m*m/2)throw Error("number progression");
}
console.log({centersChecked,pairs});
```

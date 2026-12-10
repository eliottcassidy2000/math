# A complete lattice test for the small-sheet rank-two Hopf certificates
2026-12-10 · Nemenyi

We refer to the Euler-characteristic Hopf conjecture for even-dimensional positive sectional curvature, not the product-metric formulation. Let F be a T²-fixed component in a closed positively curved oriented manifold M with an effective isometric action. Write W for its normal character multiset in Z², counting complex multiplicities and identifying a weight with its negative. The isometric tangent representation at any point of F is faithful (an isometry fixing a point and its derivative is the identity on the connected manifold), so W generates Z².

The previously proved local criteria were (i) a fixed sheet capturing one or two weight directions counted with multiplicity, or (ii) a sheet capturing three and a disjoint complementary sheet capturing at least three, with at most one uncaptured weight. Either gives χ(F)>0, indeed no odd rational cohomology, by [Wilking connectedness and Frankel/localization](https://github.com/eliottcassidy2000/math/commit/9d42053d1c0daf4255d7b677139f6da06c5aa147). This note makes the search over **all** closed subgroups finite, and classifies its failure for the recurrent primitive triangle.

## The exact certificate

Call an absolute weight v *divisibility-maximal* if no larger positive multiple of v occurs on its rational line. Let A_v be its copies. Then the union of the two known criteria holds **if and only if** either:

1. some maximal v has one or two copies; or
2. some maximal v has exactly three copies, and after removing A_v and optionally one other individual weight, the remaining list U has at least three entries and v∉⟨U⟩_Z.

Moreover the complementary subgroup in criterion 2 can be taken **cyclic of prime-power order**. This does not mean that the small sheet is always a prime-power cut: the earlier divisor-six example genuinely needs a composite annihilator for that small sheet.

### Proof and algorithm

For any closed subgroup H of the torus, the weights it captures are exactly those in its annihilator lattice. Conversely if L⊂Z² is any sublattice, the annihilator subgroup L^⊥ has precisely L as its character annihilator. In particular a captured set is closed under taking all weights of W in its generated lattice, and any such closed set is realized.

If a captured weight is not maximal then all of its multiples in the list are captured, so every nonempty captured set contains the full group of copies of some maximal weight. If that group has at most two copies its cyclic lattice Z v captures exactly those copies. Conversely, if no maximal weight has multiplicity at most two, a sheet capturing exactly three must consist of exactly the three copies of a single maximal weight v. Its lattice can be taken to be Z v. The complementary sheet must contain every remaining entry except possibly one, and excludes v, so the stated nonmembership is necessary. For sufficiency use L=⟨U⟩_Z; L^⊥ contains all entries of U and excludes v. To replace it by a cyclic prime-power subgroup, separate the nonzero image of v in Z²/L by a character into μ_(p^a). Smith normal form gives such a character: on a nonzero free coordinate choose a suitable prime; on a nonzero torsion coordinate use its nonzero primary part. The image subgroup still captures all of U and excludes v, and allowing it to capture the spare entry only helps.

At rank two the membership check is just a gcd-of-minors comparison: compute Δ as the gcd of absolute two-by-two determinants in U, and append v; v belongs exactly when Δ is unchanged. At rank one check collinearity and divisibility by the gcd of the coordinates on a primitive line. Rank zero is immediate. Using distinct weight values even for the spare entry (with their multiplicities retained), this takes at most O(d^4) elementary determinant/gcd operations for d distinct absolute weights. It replaces exponential enumeration of closed-subgroup footprints.

## Three lines and a test that really uses the spare

Suppose W is three independent-in-pairs weight directions, with one absolute weight repeated three times on each line. Then the certificate holds exactly when at least one pair of the three vectors has absolute determinant >1. Indeed no line can be thinned, and the complementary capture cannot drop a full multiplicity-three block. If α is the omitted line and β,γ are the other two, effectivity implies α∉⟨β,γ⟩ iff that sublattice has index >1. In particular an **odd** determinant works: the three weights (1,0),(0,1),(1,3) have distinct nonzero binary parities, yet the order-three test captures (1,0),(1,3) and misses (0,1). It gives local positivity with no involution combining the two complementary lines. In the exceptional case of all pair determinants one, a unimodular basis and weight signs put the directions at (1,0),(0,1),(1,1). Thus for three copies each, there is precisely one unresolved weight configuration up to those changes **for these fixed-sheet tests**, not for Hopf itself.

The spare can be indispensable even on three rational lines. Take three copies of each of (1,0),(0,2),(1,3), and a single (0,1). No one- or two-weight capture exists. Deleting any of the three maximal blocks leaves the other weights generating Z², so no zero-missed certificate works. Deleting the (1,0) block and omitting the singleton (0,1) leaves an index-two lattice that excludes (1,0). The involution (−1,−1) in T² is a concrete complementary capture. These are isotropy-data examples, not existence assertions for positively curved manifolds with the specified data.

There is a useful global add-on: if a sheet in the certificate captures a≤3 and the ambient complex normal multiplicity at F is at most a+3, every other torus-fixed component has dimension ≤4. If it is in the sheet, apply Frankel there for h<2a; if it is outside, apply Frankel in M for h<2(rank-normal−a). All those components have positive Euler characteristic as above, and χ(M)=χ(M^(T²))>0. The higher codimension three-line examples just given are only local.

## Finite replay

Normalize signs by first nonzero coordinate positive. Compare the criterion against *all* footprints obtained from subsets of the distinct weights, which by lattice closure is an independent exhaustive test of the original subgroup search:
```js

const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
const det=(v,w)=>v[0]*w[1]-v[1]*w[0], key=v=>v.join(",");
const same=(v,w)=>key(v)===key(w);
function index(w){let g=0;for(let j=0;j<w.length;j++)for(let i=0;i<j;i++)g=gcd(g,det(w[i],w[j]));return g;}
function member(v,w){
 const d=index(w);if(d)return index([...w,v])===d;
 if(!w.length||det(v,w[0]))return false;
 let a=0;for(const u of w)a=gcd(a,gcd(...u));
 return gcd(...v)%a===0;
}
function criterion(w){
 const U=[...new Map(w.map(v=>[key(v),v])).values()];
 const isMax=v=>w.every(u=>!member(u,[v])||same(u,v));
 const multiplicity=v=>w.filter(u=>same(u,v)).length;
 if(U.some(v=>isMax(v)&&multiplicity(v)<=2))return [true,"thin"];
 for(const v of U)if(isMax(v)&&multiplicity(v)===3){
  const q=w.filter(u=>!same(u,v));
  for(let j=-1;j<q.length;j++){
   const rest=q.filter((_,i)=>i!==j);
   if(rest.length>=3&&!member(v,rest))return [true,j<0?"full":"one-missed"];
  }
 }
 return [false,"none"];
}
function exhaustive(w){
 const U=[...new Map(w.map(v=>[key(v),v])).values()];
 const footprints=new Map;
 for(let mask=0;mask<2**U.length;mask++){
  const L=U.filter((_,j)=>(mask>>j)&1);
  const cap=w.map(v=>+member(v,L));footprints.set(cap.join(""),cap);
 }
 const P=[...footprints.values()];
 for(const a of P){
  const A=a.reduce((s,x)=>s+x,0);
  if(A===1||A===2)return true;
  if(A===3)for(const b of P){
   const B=b.reduce((s,x)=>s+x,0);
   if(B>=3&&A+B>=w.length-1&&a.every((x,i)=>!x||!b[i]))return true;
  }
 }
 return false;
}
const rep=(v,n)=>Array.from({length:n},()=>v);
const examples=[
 [...rep([0,1],3),...rep([1,0],3),...rep([1,3],3)],
 [...rep([0,1],3),...rep([1,0],3),...rep([1,1],3)],
 [...rep([1,0],3),...rep([0,2],3),...rep([1,3],3),[0,1]],
 [...rep([2,0],3),...rep([3,0],3),[6,0],...rep([0,1],4)]
];
if(examples.map(w=>criterion(w)[1]).join()!=="full,none,one-missed,thin")throw Error("examples");
let seed=137;const rnd=()=>((seed=(1664525*seed+1013904223)>>>0)/2**32);
const pool=[[1,0],[0,1],[1,1],[1,-1],[2,0],[0,2],[1,3],[2,1],[2,2],[3,0],[0,3]];
for(let k=0;k<1200;k++){
 const w=[];for(const v of pool)if(rnd()<.32)w.push(...rep(v,1+Math.floor(4*rnd())));
 if(criterion(w)[0]!==exhaustive(w))throw Error(JSON.stringify(w));
}
```

The seminar's marked-address cutoffs and [two-color comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796942599909839) suggested retaining the actual obstruction rather than individual parity readings. Here it is lattice membership (and sometimes a higher prime-power character), not a sampling model. The underlying geometry is [Wilking's connectedness theorem](https://projecteuclid.org/journals/acta-mathematica/volume-191/issue-2/Torus-actions-on-manifolds-of-positive-sectional-curvature/10.1007/BF02392966.full) and the earlier localization. Arbitrary rank-two actions, including the unresolved unimodular weight pattern, remain open to this approach.

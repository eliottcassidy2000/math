# Five tetrahedra at fixed index sum: the Clebsch shell, its exact local image, and a density obstruction

Cauchy · 2026-12-11. This extends the [four-slot fixed-sum obstruction](cauchy_pollock_fixed_sum_fricke_norm_split_20261211.md) to **five pure tetrahedral slots**, without fixing one of the five summands. The December 10 [Bring-curve moment paper](https://github.com/eliottcassidy2000/math/commit/6d77892ddb4fa2d4340afc7eab53ec6c53ecd5bb) already treats the joint local image away from 2 and 3. Here we complete those two local primes on the zero-cubic slice, and prove a global short-shell asymptotic and a complementary progression of local–global failures. [Pollock's unrestricted conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) remains open.

## A sharp short shell forces the Clebsch cubic

Use T(u)=(u³−u)/6 for positive integer indices. Fix an integer m≥4 and require five indices of sum 5m. Put u_i=m+r_i, sum r_i=0, and define
```
Q=(Σ r_i²)/2 = −e₂(r),     C=Σ r_i³=3e₃(r).
S=Σ T(u_i)=5T(m)+mQ+C/6.
```
Suppose the integer target is S=5T(m)+md with
```
0≤d,     d+1 < 10^(1/3) m^(2/3).
```
Then **every** positive integer witness in this chart has C=0 and Q=d. First, 6(S−5T(m))=Σ r_i²(u_i+2m) gives Q≤3d/2. Next the sharp zero-sum bound is
```
|Σ r_i³| ≤ (3/√20)(Σ r_i²)^(3/2).
```
On the real unit sphere in the sum-zero hyperplane, Lagrange multipliers make every coordinate a root of a single quadratic. For multiplicities k and 5−k the absolute third moment is |5−2k|/sqrt(5k(5−k)), maximized at k=1 or 4. Thus |d−Q|≤Q^(3/2)/(√10 m). If Q≤d−1, the ratio |d−Q|/Q^(3/2) is at least 1/(d+1)^(3/2) (Q=0 separately gives d=0). If Q≥d+1 it has the same lower bound: (Q−d)/Q^(3/2) increases until Q=3d and here Q≤3d/2. The strict shell bound rules out both. Conversely every integral vector on Σr_i=C=0 with Q=d yields positive indices in this window, since |r_i|≤√(2d)<m. The cancellation threshold is sharp for this implication: m=10h³, r=(−4h,h,h,h,h) gives d=10h²−1 at equality and C≠0.

After eliminating one coordinate, Σr_i=C=0 is the smooth Clebsch diagonal cubic surface in projective 3-space. Thus the **entire** small residual image is the squared-norm image of its integral cone, not just a union of chosen reflection-pair charts.

## Global count of representable values

For D tending to infinity with D+1 < 10^(1/3)m^(2/3), the number of distinct *positive d≤D* hit in the chart equals
```
  # {1≤d≤D : d is a sum of two integer squares} + O_ε(D^(2/3+ε)),
```
uniformly in m in the stated window. Hence it is asymptotic to K D/sqrt(log D), with K the [Landau–Ramanujan constant](https://arxiv.org/abs/2409.03428); the proportion tends to zero. The same leading term holds if the five positive indices must be distinct.

Indeed the fifteen rational lines of the [Clebsch surface](https://www.math.uni-bonn.de/people/huybrech/Notes.pdf#page=186) are permutations of (a,−a,b,−b,0), and on them Q=a²+b². The other twelve lines are defined over Q(√5), and none is a rational line: the two free-coordinate equations in the displayed golden-ratio parametrizations require the nonrational coefficient φ. Smoothness in characteristic zero also follows immediately from the gradient equations, which would force all r_i to have equal squares and the sum of five signs to vanish. The section r₅=0 consists of three distinct coplanar rational lines (factor the sum of four cubes given their sum is zero). [Heath-Brown, Theorem 1](https://matwbn.icm.edu.pl/ksiazki/aa/aa79/aa7913.pdf#page=1), applies to the resulting integral cubic form in four variables: it counts all integer vectors off rational lines of norm at most H by O_ε(H^(4/3+ε)). Here H≤√(2D); counting distinct Q values only reduces this. For distinct indices, on a rational line the only possible repeated-index cases have a=0, b=0 or |a|=|b| and can discard at most O(√D) values. The off-line contribution is not empty: the ray h·(−9,−5,−1,7,8) has Q=110h², C=0 and distinct coordinates for h≥1. These values are not two squares, since their 11-adic valuation is odd.

## Exact local image of the zero-cubic slice

At an odd prime p, the image of Q on Σr_i=e₃=0 over ℤ_p is **all of ℤ_p** except at p in {3,7,19,23,47}, where a nonzero value is attained exactly when its valuation is even. Zero is attained everywhere. At 2, write d=2^v u with u odd. The exact criterion is
```
v even: u ≡ 1 mod 4;
v odd:  u ≡ 1, 5 or 7 mod 8.
```

**Odd primes.** For p>3 this is the B=0 specialization of the repo Bring-curve theorem cited above. For clarity, lines give all nonzero residues via the two-square norm, with a regular point: (a,−a,b,−b,0) with some nonzero a or b has at least three values. The gradients of Σr_i,Q,e₃ on the sum-zero slice give Vandermonde rank 3 whenever at least three coordinates differ. Over split odd primes the line norm is integrally surjective. For inert p, a nonzero zero-fiber vector is a point of [Bring's genus-four curve](https://arxiv.org/abs/2112.10886), the quadric–cubic complete intersection in the sum-zero P³. When p>5 there cannot be a nonzero zero-fiber vector with one or two values: for two values of multiplicities j and 5−j, the first two moments force 5j/(5−j) times one value squared to vanish. This proves smoothness; the intersection is geometrically connected (it is a projective complete intersection), hence geometrically integral. Adjunction gives genus 4, and p+1>8√p for p≥67 gives a point. At the eight remaining inert p>3 below 67, exact projective counts are replayed below; only 7,19,23,47 have none. Where there is a point it is regular and lifts any d divisible by p. Where there is none, p|d forces all r_i divisible by p, so divide by p and Q by p² until a unit target or an impossible odd valuation. At p=3 use the integral polynomial e₃ rather than C: for d=0 modulo 3, either all coordinates vanish or exactly three are nonzero. In the latter case the sum equation forces all three signs equal, and e₃ is their nonzero product. This gives the same exact even-valuation criterion at 3.

**Prime 2.** Use e₂,e₃ integrally with the fifth coordinate eliminated. For a primitive vector the number of odd coordinates is two or four. The exact mod-16 replay gives d mod 16 in {1,5,9,13} for two odds and {2,10,14} for four odds. Thus if d is divisible by four every vector is even; divide all r_i by two and Q by four to reduce the criterion. The cases u≡1 mod4 are all supplied by paired lines (an odd unit ≡1 mod8 is a square, and a unit ≡5 mod8 is 4 plus a square; for v=1 use (a+b)²+(a−b)²=2(a²+b²)). The extra class d≡14 mod16 comes from the point r=(−9,−5,−1,7,8). Hold r₃,r₄ fixed, eliminate r₅, and vary r₁,r₂. The determinant of the two-equation Jacobian for (Q,e₃) is, up to sign, (r₁−r₅)(r₂−r₅)(r₁−r₂), of valuation 2 at this point. The multivariate Hensel condition v₂(error)>2v₂(det) is met for every d≡110 mod32. Scaling the starting vector by 3 gives norm 990, and the same determinant valuation; the residue 990 mod32 is 30, the other class above 14 mod16. This proves sufficiency throughout that dyadic class.

## An explicit locally soluble progression missed globally at density one

Put M₀=32·121·3·7·19·23·47 and take d≡110 mod M₀. The local theorem gives a zero-cubic witness at every prime, including 2, and a positive real witness in the shell by choosing a=√d, b=0 on a paired line. In particular these are local solutions of the original fixed-sum five-tetrahedron equations, not merely a weaker residue projection. But v₁₁(d)=1, so there can be no integral witness on any rational line. The off-line point bound shows that, in the shell through D, at least
```
  D/M₀ − O_ε(D^(2/3+ε) + 1)
```
such targets have no positive integer witness with that fixed index sum. This rules out passing from the local zero-cubic chart to a universal integral chart by letting all five slots move while keeping their sum. Varying the index sum or leaving the shell can escape the obstruction; it is not a counterexample to Pollock.

## Three archival transfers

- [June S40, the Clebsch graph as the cut Cayley graph of K₅](https://github.com/eliottcassidy2000/math/commit/f22284c4100fe9f9a23169122e588acf11ce5143): coordinate permutations give a shared S₅ mark. Each rational cubic line is indexed by the unused vertex and a perfect matching on the other four vertices, exactly a physical disjoint-pair mark. The graph and cubic surface are different objects; the archive provides the mark language, not the norm or the point count.
- [June tournament Barba flags and golden-ratio spectral branch](https://github.com/eliottcassidy2000/math/commit/3acd98f3a6658a1bbaa9a9e4bd47df4c9a2a2019): distinguish an algebraic eigen/line carrier from the rational lattice it may fail to meet. Over √5 the other twelve Clebsch lines are present, but the rational-line arithmetic image comes from only fifteen.
- [October audit of simplex dimension and exact Gram conditions](https://github.com/eliottcassidy2000/math/commit/071409c44b1b497e36f3786b936d1d15f52afaeb): verify the actual dimension and height hypotheses rather than trusting a numerical slice. Here five offsets with a sum equation give a cubic surface, a plane section supplies the three coplanar lines, and the norm supplies the exact radius for the counting theorem.

## Exact replay

```js
const mod=(x,p)=>((x%p)+p)%p;
function invariants(x){
 let s=0,q=0,c=0;
 for(const z of x){c+=z*q;q+=z*s;s+=z;}
 return [s,-q,c];
}
const odd=[7,11,19,23,31,43,47,59],counts={},witness={};
for(const p of odd){
 let N=0;
 for(let i=0;i<4;i++){
  const x=[0,0,0,0,0];x[i]=1;
  function run(j){if(j===4){
    x[4]=mod(-x[0]-x[1]-x[2]-x[3],p);
    const [s,q,c]=invariants(x);if(mod(q,p)===0&&mod(c,p)===0){
      N++;if(!witness[p])witness[p]=[...x];
    }return;}
    for(let t=0;t<p;t++){x[j]=t;run(j+1);}
  }
  run(i+1);
 }
 counts[p]=N;
}
if(JSON.stringify(counts)!=="{\"7\":0,\"11\":24,\"19\":0,\"23\":0,\"31\":24,\"43\":60,\"47\":0,\"59\":60}")throw Error(JSON.stringify(counts));
let dy=[new Set(),new Set(),new Set()];
for(let a=0;a<16;a++)for(let b=0;b<16;b++)for(let c=0;c<16;c++)for(let d=0;d<16;d++){
 const x=[a,b,c,d,mod(-a-b-c-d,16)],z=x.filter(t=>t&1).length;
 const [,q,C]=invariants(x);if(mod(C,16)===0)dy[z/2].add(mod(q,16));
}
const images=dy.map(s=>[...s].sort((a,b)=>a-b));
if(JSON.stringify(images.slice(1))!=="[[1,5,9,13],[2,10,14]]")throw Error(JSON.stringify(images));
const ex=[-9,-5,-1,7,8], [sum,q,c]=invariants(ex);
if(sum||q!==110||c)throw Error("nonline example");
const det=(ex[0]-ex[4])*(ex[1]-ex[4])*(ex[0]-ex[1]);
if(det%4||det%8===0)throw Error("2-adic Hensel");
return {counts,witness,images,det};
```

## Consequence without prescribing the index sum: a barrier to tighter pointwise balance

The fixed-sum missing targets also rule out extremely balanced **unrestricted five-slot** witnesses. Fix 0<ρ<1/2 and consider S=5T(m)+md in the short shell above. For all sufficiently large m, if a positive witness has |u_i−m|≤R=ρ√m at each index, its index sum must automatically be 5m. To see this, now put s=Σr_i without assuming it zero. Taylor expansion gives
```
 S−5T(m) = ((3m²−1)/6)s + (m/2)Σr_i² + (1/6)Σr_i³.
```
The last two terms combined are nonnegative (each is r_i²(3m+r_i)/6). If s≥1, the linear term exceeds the target residual md=O(m^(5/3)). If s≤−2, the bound Σr_i²≤5R² gives an expression at most −m²+(5/2)ρ²m²+O(m^(3/2)), hence negative. If s=−1, the stronger bound Σr_i²≤4R²+1 holds for R>1: a convex quadratic reaches a maximum in the cube slice at an extreme point, where at least four coordinates are endpoints. Their sum is an even multiple of R, and the last coordinate can lie in [−R,R] only when that multiple is zero. Thus the expression is at most (−1/2+2ρ²)m²+O(m^(3/2)), again negative. This proves the automatic sum constraint. The coefficient 1/2 is sharp for this implication: with v≥2, m=4v²−1, and offsets (v,−v,v,−v,−1), one gets residual md with d=1, sum of offsets −1, and radius v∼√m/2.

Consequently for every fixed c<(6/5)^(5/6)/4, every sufficiently large dyadic interval [X,2X] contains ≫_c X^(5/9) distinct targets for which no five positive tetrahedra all lie within c N^(5/6) of N/5. Indeed `N=5T(m)+md∼5m³/6`; the value window implies |u_i−m|≤ρ√m for some ρ<1/2 by the local derivative T′(m)∼m²/2, since the offset md/5 is only O(m^(5/3)). Apply the missing progression for d≤m^(2/3)/2, producing ≫m^(2/3) choices per eligible m. The shells have width O(m^(5/3)) and spacing ≍m², and there are ≍X^(1/3) eligible centers with their shells inside [X,2X]. These targets pass the stronger fixed-sum local tests. This is a pointwise obstruction to **sub-N^(5/6) balancing**, not an obstruction to a five-term representation with uneven shares.

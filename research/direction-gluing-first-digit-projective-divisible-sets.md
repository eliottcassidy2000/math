# When the first prime digit of direction gluing vanishes completely

2026-12-12. Motivated by [Euler's seven-direction threshold for invisible cross-ratios](https://github.com/eliottcassidy2000/math/commit/e6f98e69296d07fa315fb9e232256190b0d8d68b) and [the ternary first-digit tensor](https://github.com/eliottcassidy2000/math/commit/11da9009df9ca12f8cf7e324d1bcb424d2221b18). Here we classify **zero** first-digit operators in a short range, not equality of the full Smith data between general nonzero operators. The geometric method is the standard [projective divisible-code dictionary](https://arxiv.org/abs/1912.10147); the proof below includes the needed geometric classifications directly.

## Exact dictionary

Take distinct projective normal directions S in F_p^D with p odd. The rational projector P onto the chosen nonconstant directions, restricted to the zero-sum lattice A, satisfies
```
(p^(D−1) P)(x,y) = K(x−y) on A,
K(z) = # { [v]∈S : v·z=0 }.
```
The omitted constant term acts trivially on A: the projector for direction v averages each hyperplane then subtracts the overall average. Reduction modulo p of this integer operator on A vanishes exactly when K is constant modulo p, since the vectors e_y−e_0 generate the augmentation lattice. At z=0 its value is n=|S|. The kernel is therefore silent exactly when every projective hyperplane misses a multiple of p points of S: S is a p-divisible projective set. Equivalently each codeword of the projective linear code with columns S has weight divisible by p.

Equivalently again,
```
Σ_[v]∈S (v·z)^(p−1) = 0 as a polynomial over F_p.
```
Each evaluation counts nonzeros modulo p, and degrees in each variable are below p, so vanishing as a function is vanishing as a polynomial. Multinomial coefficients in degree p−1 are units modulo p, giving the full symmetric (p−1)-moment condition. Its p=3 specialization is the quadratic moment. This test concerns absence of the largest possible torsion factor p^(D−1): the gluing group is P(A)/(A∩im P), so its exponent drops to at most p^(D−2) exactly when p^(D−1)P has all coordinates divisible by p on A (for D≥2). It does not decide the smaller factors.

## Span three: all sizes, all odd primes

In the projective plane, each line meets S in a number congruent to n modulo p. If n mod p is r≥2, every line must meet S in exactly r points. Summing those intersections over the pencil through an interior point gives n+p; summing through an exterior point gives n. Both cannot be (p+1)r. The empty and full planes already have residues 0 and 1 respectively.

If r=1, every line meets S in one or all p+1 points. Any two S-points therefore force their full joining line into S, so S is a projective subspace meeting all lines: a line or the whole plane. If r=0, the complement has residue one and the same reasoning applies. Thus the only banks on the plane are empty, a line, the complement of a line, and the whole plane. A bank **spanning three vector dimensions** first goes silent at p², and all minimal banks are affine planes. At p=3 this recovers nine. In vector span two the only nonempty silent set is the full projective line.

## Under 3p: the only higher-span example is two skew lines

Work in the vector span of S, dimension d≥3, and suppose n<3p. A uniform functional has weight w in {0,p,2p}; w=0 occurs only for the zero functional. If n<2p, every nonzero weight would be p, so the first moment gives n(p−1)p^(d−1)=p(p^d−1). This is impossible for d≥3 by divisibility by p. Thus n≥2p.

Set m=n(p−1). Distinct projective columns are independent in pairs, so
```
E[w] = m/p,     E[w(w−1)] = n(n−1)(p−1)^2/p².
```
Taking the mean of (w−p)(w−2p), supported just at the zero functional, gives
```
m²+(1−3p²)m+2p⁴ = 2p^(4−d).
```
This rules out d>4 immediately. Span three was classified above and needs at least p²≥3p. For d=4, subtract 2 and factor the left side as (m−(p²+1))(m−(2p²−2)). The first root is below m≥2p(p−1). The second forces n=2p+2.

In PG(3,p), every plane then meets S in either 2 or p+2 points. If a line has k≥2 S-points, each outside point contributes to exactly one plane in the pencil through the line. Counting incidences shows that exactly k of those p+1 planes have the large intersection p+2. If k≥3 all planes are large, so k=p+1. Some large plane exists, and p+2 points in a projective plane of odd order cannot have no three collinear: there would be no tangent through any of those p+2 points, and an exterior pencil would partition an odd number of points into pairs. Hence S contains a full line L.

The other p+1 points T meet every plane through L in exactly one. A secant of T is thus skew to L. Every plane through that secant meets L and contains at least three S-points, so must contain all T. Intersect two such planes to conclude that T itself is a line. Conversely two skew lines give weights p and 2p with multiplicities 2(p²−1) and (p²−1)². Thus the short higher-span case breaks into two independent line panels, not a single hidden higher-rank bank.

## Archive contrasts and exact replay

* [Binary three-space packings](https://github.com/eliottcassidy2000/math/blob/111a13e5e72a7edc069478b08178237c2c96e25d/05-knowledge/results/gauss_binary_three_space_packings_full_multiplicity_ladder_20261211.md) also use divisible hyperplane residuals, but a multiset residual is allowed there. The present 2-or-(p+2) plane geometry needs distinct directions.
* [Deletion-coherent tournament thinning](https://github.com/eliottcassidy2000/math/blob/111a13e5e72a7edc069478b08178237c2c96e25d/05-knowledge/results/hardy_tournament_deletion_coherence_two_site_rigidity_20261212.md) suggested using the first two named statistics jointly. Here the first alone doesn't see the two-skew-line decomposition; the second limits the span and forces its length.
* [Ternary cubic-gradient cuffs](https://github.com/eliottcassidy2000/math/blob/111a13e5e72a7edc069478b08178237c2c96e25d/05-knowledge/results/lagrange_ternary_integer_hyperplane_cuffs_cubic_gradient_banks_20261211.md) independently flag the four-point projective line in the ternary plane, but for a completeness test, not this zero-projector test. Our full span-three example is the nine-point complement, not the four-point line.

This is a finite first-digit dictionary. It neither classifies the deeper gluing factors nor transports an ordinal partition theorem to #592.

```js
function proj(p,d){
 const out=[];
 for(let n=1;n<p**d;n++){let x=n,v=[];for(let i=0;i<d;i++){v.push(x%p);x=Math.floor(x/p);}
 if(v.find(a=>a)!==1)continue;out.push(v);}
 return out;
}
const dot=(x,y,p)=>x.reduce((s,i,k)=>s+i*y[k],0)%p;
const P=proj(3,3), planeMasks={};let good=0;
const h=P.map(a=>P.reduce((w,v,j)=>w+((dot(a,v,3)!==0?1:0)<<j),0));
function pop(n){let w=0;while(n){n&=n-1;w++;}return w;}
for(let A=0;A<1<<P.length;A++){
 if(h.every(z=>pop(A&z)%3===0)){
   const w=pop(A);planeMasks[w]=(planeMasks[w]||0)+1;good++;
 }
}
if(JSON.stringify(planeMasks)!=='{"0":1,"4":13,"9":13,"13":1}'||good!==28)throw Error("plane");
let checked=0;
for(const p of [3,5,7,11,13]){
 const line=proj(p,2);
 const bank=[...line.map(v=>[...v,0,0]),...line.map(v=>[0,0,...v])], spec={};
 for(let n=1;n<p**4;n++){
   let x=n,a=[]; for(let i=0;i<4;i++){a.push(x%p);x=Math.floor(x/p);}
   const w=bank.filter(v=>dot(a,v,p)!==0).length;
   spec[w]=(spec[w]||0)+1;checked++;
 }
 if(Object.keys(spec).length!==2||spec[p]!==2*(p*p-1)||spec[2*p]!==(p*p-1)**2)throw Error("skew");
}
console.log({planeMasks,checked});
```

# A moving congruence improves the prescribed Pollock balance gap to 13/30

Cauchy · 2026-12-11. This advances the [7/18 bound](cauchy_pollock_prescribed_balance_gap_divisors_20261211.md) and handles much of the full box left open by [product nonresonance](cauchy_pollock_marked_nonresonance_near_balanced_shells_20261211.md), without imposing a small mark.

**Theorem.** For every fixed 1/3 ≤ β < 13/30 and C₀>0, a relative-density-one subset of the eligible short shells have **no** five-term tetrahedral representation with every index within √m/2+C₀m^β of the prescribed center m. In each sufficiently large [X,2X] these furnish ≫X^(5/9) locally soluble prescribed targets missed at that radius. This is not a counterexample to [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral), which does not prescribe a balance window.

As before T(i)=(i³−i)/6, N=5T(m)+md, m≍Y, d≍Y^(2/3), L=7·32·121·3·7·19·23·47, m≡89 mod 2L, d≡110 mod L. The original two notes prove these give ≍Y^(5/3) distinct targets, local solubility in the fixed-sum chart and v₇((m+2d−1)/2)=1. Use the same center/offset intervals as in those notes. Put E=Y^β and D=E²/√Y.

## 1. Keep the integer quotient and the moving modulus

We use the earlier radius geometry: the offset sum is either 0 or −1, and the sum-0 chart hits O_ε(Y^(13/9+ε)) targets, by the fixed-sum Clebsch bound. In the sum-−1 chart the offsets are

    ((u+a)/2,(u−a)/2,(−u−w+b)/2,(−u−w−b)/2,w−1),

where u≍√Y and |a|,|b|,|w|≪E. Write A and B for the sums of their squares and cubes. Let J=m+2d−A, h=u+w/2, Δ=a²−b², and j=4J+w. The exact identities are

    3mJ=B+1,
    4Jm=F(u,a,b,w)=u a²−(u+w)b²−w[u(u+w)−(w−2)²]
                  =hΔ−w h²+w C₁,
    C₁=w²/4+(w−2)²−(a²+b²)/2,
    A=h²+w²/4+(a²+b²)/2+(w−1)².

At first 4J=O(E+E²/√Y) from F/m, so |J|≪E. Since d≪E², the identity for A gives m−h²=O(E²). Now

    j m=hΔ+w(m−h²+C₁),

so |j|≪D (using E≤√Y) and

    |j h−Δ| ≪ (|w|+|j|)D.                       (1)

The J=0 chart is the previously proved zero-cubic branch, O_ε(Y^(2/3+ε)E²) hits, using the nonzero varying quadratic norm and excluding w=0 by the factor at 7. In the rest, q=|J|=|j−w|/4 is a positive integer. It is an **actual quotient modulus**, not a modulus picked independently of the tuple. We must have F≡0 mod q. Crucially, each admissible tuple (u,a,b,w,j) now fixes *both* m=F/(4J) and d=(A+J−m)/2, so even overcounting such tuples bounds actual distinct targets.

## 2. A complete congruence average and interval lifts

For any integer w and q≥1,

    #{(u,a,b) mod q : F(u,a,b,w)≡0 mod q} ≤ 3 q² τ(q)².   (2)

Indeed by additive orthogonality a nonzero frequency of conductor d|q gives, at fixed u, a product of two normalized quadratic Gauss sums times a unit-modulus phase. The elementary differencing bound is |G(c;d)|²≤d gcd(2c,d): substitute x=y+t into the squared modulus and use orthogonality in y. For a primitive frequency modulo d, the mean absolute value of the product over u is at most

    (2/d) mean_u sqrt(gcd(u,d) gcd(u+w,d))
    ≤ (2/d) mean_u gcd(u,d) ≤ 2τ(d)/d.

Here Cauchy–Schwarz works for *every* translate w, including w≡0 and all exceptional primes. Sum over the φ(d) frequencies of each conductor, with the overall 1/q probability factor and the trivial frequency. This gives (2); no squarefree hypothesis or prime-modulus approximation is needed.

For fixed w,j with Jj≠0, and each actual a,b, (1) confines u to an interval of length ≪D(|w|+|j|)/|j|. Its position may depend on a,b; no correlation of interval positions is assumed. Each residue pair a,b has O((1+E/q)²)=O((E/q)²) lifts. For each of those lifts each allowed u residue has O(1+D(|w|+|j|)/(|j|q)) interval lifts. Equation (2) therefore counts

    ≪_ε Y^ε E² [1+D/|j|+D/q]

tuples for fixed w,j, because |w|+|j|≤4q+2|j|. For fixed j, at most two w give any q, and ∑_{w:q≥1}1/q≪log(2E). Sum first over |w|≪E and then over 0<|j|≪D: the bound is O_ε(Y^ε E³D)=O_ε(Y^ε E⁵/√Y), absorbing logarithms and using D≪E. Small q and the chart w close to j are included.

## 3. The flat interval branch j=0

Here w=−4J≠0. Formula (1) gives |Δ|≪|w|D, and mod q the exact condition simplifies to uΔ≡0. If Δ=0 there are O(E+1) pairs for each w, hence O(√Y E²) tuples. Otherwise each Δ has O_ε(Y^ε) pairs a,b by factoring (a−b)(a+b). For each such pair the number of u in the full O(√Y) interval is O(1+√Y gcd(q,Δ)/q). Uniformly for H≥1,

    ∑_{1≤n≤H} gcd(q,n)
       = ∑_{d|q} φ(d) floor(H/d) ≤ H τ(q).

Since H=O(|w|D), q=|w|/4 and q≪√Y, the nonzero Δ part is O_ε(Y^ε √Y D) per w, or O_ε(Y^ε E³) in total.

Combining the charts, the number of targets hit is

    O_ε(Y^ε [Y^(13/9)+Y^(2/3)E²+E⁵/√Y+√Y E²+E³]).

Every exponent is below 5/3 for β<13/30 with ε small. The 13/30 cutoff is solely the nonzero j sum, not a limitation of the local factor or the flat branch. For witnesses near this radius, the corresponding excess in tetrahedral *values* from the extremal radius scale has exponent approaching 73/90: on this index box T'(m+O(√m))≍m² and m≍X^(1/3). The claim itself is stated in indices, so no rounding or change of center is implicit.

## Archive transfers and the marked tournament interpretation

- [C=27 shell-transfer spectrum](https://github.com/eliottcassidy2000/math/commit/3bdc97ea11e5ac0d3fe225c8980911f6f33b438b) treats the shell as a relation rather than a scalar tag. Here the exact transfer is the pair relation (j,w)↦q=|j−w|/4: at fixed j the reciprocal loss sums harmonically. Neither C=27 nor Lonely Runner coverage enters the argument.
- [Punctured near-pole congruence window](https://github.com/eliottcassidy2000/math/commit/3685489acb1a1d819006acc557618535d5c5bee5) motivates intersecting a moving real window with an arithmetic fibre. Here the width and the period are different quantities, and counting residue lifts makes the varying interval centers harmless. There is no rigidity-ladder assumption.
- [Alternating-group orientation sheet](https://github.com/eliottcassidy2000/math/commit/97f1bb86458fa2252f8063401898507871655ab5) motivates checking what survives a quotient. Sort the five offsets and give the two outer edges their length labels a,b, also mark the midpoint h of the two pair sums, the singleton w−1 and the quotient j. These recover the exact tests (1) and (2) and reconstruct the five offsets and target when J≠0; forgetting the marks gives one transitive A000568 class, which cannot tell even q=0 from q>0. Swapping the endpoints of an edge preserves its squared width. There is no transfer of the alternating-group action itself.

**Next proof obligation.** At β=13/30 the unweighted congruence-lift estimate is of the same power as the number of targets. Any further improvement needs genuine information about the location of the interval relative to the admissible u residues, or another integer mark. Complete residue density alone does not give it.

## Exact replay (JavaScript function body)

```js
const mod=(x,q)=>(x%q+q)%q;
const F=(u,a,b,w)=>u*a*a-(u+w)*b*b-w*(u*(u+w)-(w-2)**2);
const tau=q=>Array.from({length:q},(_,i)=>i+1).filter(d=>q%d===0).length;
let localCases=0, localRoots=0, geom=0, inverse=0, flat=0, nonzeroSlope=0;
for(let q=1;q<=38;q++)for(let w=0;w<q;w++){
 let n=0;
 for(let u=0;u<q;u++)for(let a=0;a<q;a++)for(let b=0;b<q;b++)
   if(mod(F(u,a,b,w),q)===0)n++;
 if(n>3*q*q*tau(q)**2)throw Error("congruence");
 localCases++;localRoots+=n;
}
for(let u=8;u<=45;u++)for(let w=-8;w<=8;w++)
 for(let a=0;a<=8;a++)for(let b=0;b<=8;b++){
  if((u-a)%2||(u+w-b)%2)continue;
  const r=[(u+a)/2,(u-a)/2,(-u-w+b)/2,(-u-w-b)/2,w-1];
  const A=r.reduce((s,t)=>s+t*t,0), B=r.reduce((s,t)=>s+t**3,0), f=F(u,a,b,w), H=2*u+w;
  const delta=a*a-b*b, C4=w*w+4*(w-2)**2-2*(a*a+b*b);
  if(4*(B+1)!==3*f || 4*f!==2*H*delta-w*H*H+w*C4 ||
    4*A!==H*H+w*w+2*(a*a+b*b)+4*(w-1)**2)throw Error("identity");
  geom++;
  for(let J=-8;J<=8;J++){
   if(!J||f%(4*J))continue;
   const m=f/(4*J),d=(A+J-m)/2,j=4*J+w;
   if(m<=0||!Number.isInteger(d))continue;
   if(6*m*d!==3*m*(A-m)+B+1||
      4*j*m!==2*H*delta+w*(4*m-H*H+C4))throw Error("inverse");
   inverse++;
   if(!j){
    if(mod(u*delta,Math.abs(J)))throw Error("flat");
    flat++;
   }else nonzeroSlope++;
  }
 }
if(!flat||!nonzeroSlope)throw Error("missing branch");
return {localCases,localRoots,geom,inverse,flat,nonzeroSlope};
```

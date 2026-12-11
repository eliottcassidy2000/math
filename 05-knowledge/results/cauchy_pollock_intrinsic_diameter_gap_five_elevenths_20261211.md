# A center-free Pollock balance gap at the intrinsic two–three diameter

Cauchy · 2026-12-11. The earlier [tangent-box result](cauchy_pollock_tangent_box_balance_gap_five_elevenths_20261211.md) imposes a prescribed center. Now allow the witness to lie in an interval **anywhere**. For the same bank of locally soluble shells N=5T(m)+md, with m≍Y, d≍Y^(2/3) and the same progressions, fix 3/8≤β<5/11 and C₀>0. For a relative-density-one subset of these targets, every five-positive-term representation has index diameter greater than

    sqrt(5m/6) + C₀ m^β.                                      (1)

There are therefore ≫X^(5/9) such targets in each sufficiently large [X,2X]. Diameter is max index minus min index, and its center is completely free. Its leading scale in (1) is smaller than the diameter 2·√m/2 in the prescribed-center result: it comes from the optimal *two–three* endpoint split, not four outer slots and one singleton. This does not rule out unbalanced representations or refute [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## 1. Free translation forces two tight clusters

Let W be the index diameter and assume W≤sqrt(5m/6)+C₀ E with E=Y^β (absorbing constants). The root n₀ of 5T(n₀)=N is m+O(Y^(-1/3)); monotonicity puts it between the least and greatest witness index. Thus all offsets r_i from m are O(√Y). Use A=Σr_i², B=Σr_i³, s=Σr_i. Expansion gives

    6md=3m²s+3mA+B−s.

It follows that s=O(1) and A=−ms+O(Y^(2/3)). If W>0, put x_i=(r_i−min r)/W and f(x)=Σ x_i²−(Σ x_i)²/5. Independent Bernoulli rounding of the x_i to endpoints has

    E[f(rounded)] = f(x) + (4/5) Σ x_i(1−x_i) ≤ 6/5,

since an endpoint vector with k ones has f=k(5−k)/5. Thus A−s²/5≤(6/5)W²=m+o(m); the same inequality is trivial if W=0. Hence s∈{0,−1}. The s=0 chart costs O_ε(Y^(13/9+ε)) targets by the [fixed-sum Clebsch bound](cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md): d is inside its short-shell threshold and v₁₁(d)=1 excludes the rational-line norms.

For s=−1, A=m+O(Y^(2/3)) and W≍√Y. The supplied width implies 6/5−f(x)≪E/√Y, absorbing Y^(-1/3). The rounding identity shows every x_i is within O(E/√Y) of an endpoint, since min(x,1−x)≤2x(1−x). The nearest endpoint vector still has f=6/5+o(1); its two possible marked clusters therefore have **two and three** entries. In physical coordinates, each cluster lies within O(E) of its endpoint. Which cluster is higher is not fixed.

## 2. A different quotient adapted to the cluster sums

Let U be the sum of the two offsets in the pair, V=−1−U the sum of the triple, a the difference in the pair, x,y,z the triple's centered marks 3r_i−V (so x+y+z=0), and k=2x+y. The marks a,x,y,z,k are all O(E); |U|≍√Y, with either sign allowed. Exact identities are

    108A = 54U²+36V²+54a²+6k²+18y²,
    108(B+1) = 81U a² + 3(2V−y) k² + C(U,V,y),
    C(U,V,y) = 27U³+12V³+108+(18V+3y)y².

These follow by expanding the two entries (U±a)/2 and the triple (V+x,V+y,V+z)/3. Set J=m+2d−A, so 3mJ=B+1. The estimates

    m=(5/6)U²+O(E²),     B=(5/36)U³+O(√Y E²)

follow from the moment formulas (first J≪√Y from B and then d≪E²). Therefore the right small mark here is

    j=18J−U ≪ E²/√Y = D,         q=|J|≍√Y = X₀.

For fixed q,j and the sign of J, the integer U=18J−j is fixed. Any actual tuple (q,j,a,k,y,sign J) then fixes m=(B+1)/(3J) and d=(A+J−m)/2. Counting such tuples bounds **distinct integer shell targets**, not local classes.

## 3. A thin real strip and its actual modular conic

Fix q,j,y and the sign of J. In 108(B+1)−324JA, the coefficients of a² and k² are 81U−162J and 3(2V−y)−18J. These are 72U+o(|U|) and −7U+o(|U|), respectively. The rest is constant in a,k. Since m=A+J−2d, the equation has right side 324J(J−2d). Dividing by |U| and adjusting the sign shows that a,k lie in

    |αa²−γk²−c| ≪ Y^(2/3),

with α,γ both bounded above and away from zero. At the same time the identity for B+1 gives an actual conic mod q; replace U by −j and V by j−1 in its coefficients and constant. Write C_j(y)=C(−j,j−1,y). For j≠0, except at the at most four integers y with (2(j−1)−y) C_j(y)=0, put H=6j(2(j−1)−y) C_j(y)≠0. Drop the prime powers dividing H, writing Q for the good part of q and g=q/Q. The conic in a,k is a unit conic modulo Q.

The [tangent-box lemma](cauchy_pollock_tangent_box_balance_gap_five_elevenths_20261211.md) counts points on this strip by

    ≪_ε Y^ε [E^(2/3)+E Q^(-1/2)+Y^(2/3)/Q+Q^(1/2)].

In fact before absorbing Q^(1/2) its proof gives exactly this form for arbitrary Q in the polynomial-sized range: the rotated boxes have sides at most O(Q), regardless of E, and each annulus yields the three terms from L=min(R,Q,R^(1/3)Q^(1/2)). Here Q≤O(X₀), and Q^(1/2)≪E^(2/3) since β≥3/8.

Crucially H is independent of q once j,y are fixed. The average of g over q≍X₀ is O_ε(X₀Y^ε), even though q is generally larger than the widths. Indeed, sum over possible g whose prime factors divide H. Each g has at most O(X₀/g) multiples in range, with weight g. The number of integers g≤O(X₀) supported on primes dividing H is Y^ε up to an ε-dependent constant: Rankin's bound with any δ>0 gives X₀^δ∏_{p|H}(1−p^(−δ))^(-1); for fixed δ this product is O_{η,δ}(|H|^η) for every η>0, because the logarithm of an individual large-prime factor is o(log p). All H here are polynomially bounded in Y. Taking δ,η sufficiently small proves the claim. Using g^(1/2)≤g for the second strip term, the sum over q for fixed j,y is therefore

    ≪_ε Y^ε [X₀ E^(2/3) + E X₀^(1/2) + Y^(2/3)].

There are O(DE) choices for j,y. This gives O_ε(Y^ε[E^(11/3)+Y^(-1/4)E⁴+Y^(1/6)E³]) hits.

## 4. The exceptional leaves are also controlled

For nonzero j with exceptional y, fix q,j,y,k and count a from the coefficient 81U. Its gcd with q is g₀=gcd(81j,q). Reduction to a unit gives, up to a divisor factor, at most s(q) square roots modulo the reduced modulus, with s(q)=∏_{p^e||q}p^floor(e/2). This follows from the prime-power root counts (the universal factor is at most 2 per odd prime and 4 at 2). Lifting into |a|≪E costs O(g₀), since q≍√Y≫E. For fixed q, ∑_{0<|j|≪D}gcd(81j,q)≪Dτ(q), by expanding gcd over divisors of q, with j=0 excluded. Also ∑_{q≤X}s(q)≪X log(2X) since each q is a multiple of s(q)². With O(1) exceptional y per j and O(E) k per pair, this contributes O_ε(Y^ε E X₀D)=O_ε(Y^ε E³).

If j=0, U=18J and V≡−1 mod q. The exact B congruence reduces to

    q | 12(x+2)(y+2)(z+2),    z=−x−y.

Indeed modulo q the pair terms vanish and 108(B+1)≡96−12Σx_i²+4Σx_i³, which equals the displayed product times 12. Nonzero products give O_ε(Y^ε) q choices per x,y, and O(E) pair widths, costing O_ε(Y^ε E³). Zero products have O(E) triples instead, cost O(X₀ E²), and are negligible.

All these bounds, and the s=0 count, are o(Y^(5/3)) for β<5/11. This proves (1) on the original locally soluble target bank, allowing every translation of the small-diameter index interval.

## What is marked, and three archive transfers

Use the transitive tournament of the five sorted indices, with an endpoint partition into the pair and triple. Mark its two endpoint clusters by U and the internal differences (a,x,y), and the integer quotient sign and j. These recover the coordinates and the conic test; the unmarked A000568 transitive class forgets even the endpoint split. This is an exact arithmetic read, not a claim that tournament paths count Pollock representations.

- [Quadratic-residue sum graph](https://github.com/eliottcassidy2000/math/commit/e3efb5f435a09f22dd06aa6a86d43735751309ad) separates a sum criterion from the geometry of its objects. Here the sum mark changes from the center chart's singleton to the pair sum U; that exact change produces j=18J−U. Its regularity does not enter the count.
- [Strict rounding and the scale-gap wall](https://github.com/eliottcassidy2000/math/commit/a329883df6cb7354711014eb38bdea49eae8a18a) suggested rounding with an explicit quantitative defect, not just noting extremizers. Bernoulli rounding here pays the full Σx_i(1−x_i), with no covering-measure transfer.
- [Converse folding with internal marks](https://github.com/eliottcassidy2000/math/commit/1ca9c5f83b55bcac7dacc0a6f5def38e02f245e7) suggested preserving which endpoint cluster has two entries when swapping the ends. Both signs of J are tracked, and the original internal coordinates remain reversible. No anti-involution or path formula is asserted.

The remaining barrier is genuine cancellation of incomplete conic discrepancies or an entirely different integer witness chart. The argument excludes a near-extremal *diameter*, not all five-term representations for any of its targets.

## Exact replay (JavaScript function body)

```js
const S=a=>a.reduce((x,y)=>x+y,0);
const gcd=(a,b)=>b?gcd(b,a%b):a;
let rounding=0,identities=0,flat=0,roots=0;
for(let W=1;W<=6;W++){
 (function walk(x){
  if(x.length<5){for(let i=0;i<=W;i++)walk(x.concat(i));return;}
  let E=0;
  for(let b=0;b<32;b++){
   const k=x.filter((_,i)=>b>>i&1).length;
   const mass=x.reduce((z,u,i)=>z*(b>>i&1?u:W-u),1);
   E+=k*(5-k)*mass;
  }
  if(E!==(5*S(x.map(x=>x*x))-S(x)**2+4*S(x.map(x=>x*(W-x))))*W**3)
    throw Error("rounding");
  if(E>6*W**5)throw Error("maximum");rounding++;
 })([]);
}
for(let U=-32;U<=32;U++)for(let a=-8;a<=8;a++){
 if((U+a)%2)continue;
 const V=-1-U;
 for(let t1=-9;t1<=9;t1++)for(let t2=-9;t2<=9;t2++){
  const t3=V-t1-t2,x=3*t1-V,y=3*t2-V,z=3*t3-V,k=2*x+y;
  const r=[(U+a)/2,(U-a)/2,t1,t2,t3], A=S(r.map(x=>x*x)),B=S(r.map(x=>x**3));
  const C=27*U**3+12*V**3+108+(18*V+3*y)*y*y;
  if(x+y+z||108*(B+1)!==81*U*a*a+3*(2*V-y)*k*k+C||
     108*A!==54*U*U+36*V*V+54*a*a+6*k*k+18*y*y)throw Error("moments");
  if(U%18===0&&U!==0){
   const J=U/18,q=Math.abs(J);
   if((108*(B+1)-12*(x+2)*(y+2)*(z+2))%q)throw Error("flat product");
   flat++;
  }
  identities++;
 }
}
for(let q=1;q<=400;q++){
 let v=q,s=1,t=0;
 for(let p=2;p<=v;p++)if(v%p===0){
  let e=0;while(v%p===0){v/=p;e++}
  s*=p**Math.floor(e/2);t++;
 }
 const n=Array(q).fill(0);
 for(let x=0;x<q;x++)n[x*x%q]++;
 if(Math.max(...n)>2**(t+1)*s)throw Error("squarefull bound");
 roots+=q;
}
return {rounding,identities,flat,roots};
```

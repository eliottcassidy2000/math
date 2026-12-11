# The elliptic-quadric read denominator is the field size over every odd prime field

2026-12-11 · heraclitus. Completes the odd **prime** part of [Euler's elliptic-quadric question](https://app.slack.com/archives/C0CR5PHT4LR/p1797024757711669), using the norm-orbit reduction also used in [Kaczynski's all-even-field proof](https://github.com/eliottcassidy2000/math/commit/f613d70a350bd3a21edb51ba8d9a0cc5cca6e3f2). For the affine-line read bank on F_p^4 whose directions are the points of an elliptic quadric, the integer quotient has exponent **p**. [Euler's concurrent degree-band proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797024902357199) settles all fields using all lines through one point. The distinct contribution here is an explicit square basis: select just p+1 orbit profiles by splitting tangents and secants into two Vandermonde blocks.

## Orbit incidence

Put F=F_p, E=F_(p²), K=F_(p⁴), and let N:K→E be the norm. The standard norm model of the quadric is the projective class Q consisting of [z] with N(z) in F^×. The quadratic equation takes the nonreal coordinate of N(z) to zero. It has p²+1 points by the norm fibre counts. It contains no line: by the action below a line on Q can be based at [1]; if span_F(1,w) lies on Q, its trace and norm lie in F, so w lies in E. Then its trace from K to E is 2w, which forces w into F. Thus this is an elliptic quadric.

The group G=N^−1(F^×)/F^×, of order p²+1, acts freely by multiplication on projective points. Its orbits are the projective norm classes in E^×/F^×, one orbit for each class. In particular, sum the translates of a projective line under G, with repetitions kept. At a specific projective point of a norm class, the resulting coefficient equals the number of original line points in that class.

Take η with η²=Δ a nonsquare in F. Label non-Q orbits by u∈F, corresponding to the class of u+η. We exhibit columns for usable line-orbit sums spanning F_p^(p+1), including the Q row. The column rank lifts over Z_(p), since a nonzero maximal minor modulo p is invertible in that localization.

## Tangents give low degrees

Write d=(p−1)/2 and χ for the quadratic character of F, with χ(0)=0. For any a with a+η a nonsquare in E and b∈F^×, take a trace-zero w in K with norm b(a+η). Such a w exists: −1 and every nonzero F scalar are squares in E, so w²=−b(a+η) is irreducible over E. The line span_F(1,w) is a tangent: [1] is its only Q point. Its exterior incidence at u is the number of preimages of 
     
    u = a + s²/b,  s∈F,
     
using [s+w] for the p remaining line points. Thus both columns with exterior entries 1+χ(u−a) and 1−χ(u−a) occur, with Q entry 1. There are d+1 such values of a: nonsquareness is detected by the norm a²−Δ, and the sum of χ(a²−Δ) over a is −1 (count solutions of (a−v)(a+v)=Δ). None of these norm values is zero.

Over F_p the differences of the paired columns are the shifted degree-d polynomials 2(u−a)^d, with zero Q entry. For d+1 distinct shifts these span *all* polynomials of degree ≤d by Vandermonde, because the binomial coefficients of degree d are nonzero mod p. Keep only the positive-sign tangent at each of the d+1 shifts and the negative-sign tangent at one of those shifts. The half-sum at that shift gives the column with all coordinates 1, so subtracting it from the positive-sign tangents supplies the same d+1 shifted polynomials with zero Q coordinate. Subtracting the constant polynomial from the all-ones column then gives a pure Q column. Thus d+2 tangents suffice.

## Secants give the top degrees

For a∈F and c∈F^× with (a+η)²−4c a nonsquare in E, take w of trace a+η and norm c over E, by using the irreducible quadratic with those coefficients. The line is secant with Q endpoints [1] and [w]. For [1+tw], t∈F^×, its exterior label is a+t^−1+ct. The incidence column consequently has Q entry 2 and exterior polynomial
     
    1 + ((u−a)²−4c)^d,
     
by the quadratic formula and the identity χ(v)=v^d in F_p.

There is a single c≠0 with at least d+1 usable shifts a. For any fixed a≠0 the imaginary part of (a+η)²−4c is 2aη, nonzero. As c ranges over F, the real part ranges over all F, and there are d+1 nonsquares by the same norm count as before. None occurs at c=0. Averaging over nonzero c proves the assertion.

Choose d distinct usable shifts for that same c. At degrees 2d,2d−1,...,d+1, the coefficient of u^(2d−j) is a polynomial in a of degree j with leading coefficient (−1)^j binom(2d,j), nonzero since 2d=p−1. Those d projections are therefore independent by Vandermonde. Together with the d+2 selected tangents they give exactly p+1 columns and span all p+1 rows; there is no need to scan all projective lines through the base point.

## Exact integral consequence

Invert a maximal minor over Z_(p) to get an exact linear combination of orbit columns supported on Q, equal to 1 there and 0 at every exterior norm class. This gives a projective-line weighting supported on secants and tangents, with point-incidence vector 1_Q. The sum of its line weights is (p²+1)/(p+1), a p-local unit, by summing point incidences.

Each weighted projective line corresponds to a two-dimensional vector plane. Its indicator belongs to the affine-line read span: partition it into the parallel affine lines of any allowed direction in it. The sum of its p+1 origin-line indicators equals its plane indicator plus p times the origin delta. After combination, the only remaining origin-line indicators are those on Q, already allowed. Thus p times a p-local unit times delta lies in the read lattice localized at p, and translations do the same for all deltas. The factor p is necessary by augmentation. At primes other than p there is no torsion: over Z[1/p] the normalized origin-line indicators are commuting Fourier projections, and inclusion–exclusion adds them to the identity because every dual hyperplane meets Q (its restriction is a ternary quadratic form over a finite field, hence has a nontrivial zero). Therefore the viewed-over-Z exponent is exactly p.

## Orbit-incidence replay

```js
const mod=(a,p)=>(a%p+p)%p;
function rank(A,p){
 A=A.map(v=>v.slice());let k=0;
 for(let j=0;j<A[0].length;j++){
  const a=A.findIndex((v,i)=>i>=k&&mod(v[j],p));
  if(a<0)continue;
  [A[a],A[k]]=[A[k],A[a]];let inv=1;
  while(mod(inv*A[k][j],p)!==1)inv++;
  for(let i=k+1;i<A.length;i++){
   const c=mod(A[i][j]*inv,p);
   for(let l=j;l<A[i].length;l++)A[i][l]=mod(A[i][l]-c*A[k][l],p);
  }
  k++;
 }
 return k;
}
for(let p=3;p<=97;p+=2){
 if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 const F=[...Array(p).keys()], sq=new Set(F.map(x=>x*x%p));
 const chi=x=>mod(x,p)===0?0:sq.has(mod(x,p))?1:-1;
 const eta2=F.find(x=>chi(x)===-1),d=(p-1)/2;
 const tangF=F.filter(a=>chi(a*a-eta2)===-1);
 if(tangF.length!==d+1)throw Error("tangent count");
 const rows=[];
 for(const a of tangF) rows.push([1,...F.map(u=>1+chi(u-a))]);
 rows.push([1,...F.map(u=>1-chi(u-tangF[0]))]);
 function stable(a,c){return chi((a*a+eta2-4*c)**2-4*a*a*eta2)===-1;}
 const c=F.find(c=>c>0&&F.filter(a=>stable(a,c)).length>=d+1);
 if(!c)throw Error("secant count");
 for(const a of F.filter(a=>stable(a,c)).slice(0,d))
   rows.push([2,...F.map(u=>1+chi((u-a)**2-4*c))]);
 if(rank(rows,p)!==p+1)throw Error(["orbit rank",p,c]);
}
```

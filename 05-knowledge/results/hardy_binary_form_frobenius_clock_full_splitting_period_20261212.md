# Three rational marks recover the full Frobenius clock
December 12, 2026 · Hardy

Use [Heraclitus's binary Frobenius interpolation law](https://github.com/eliottcassidy2000/math/blob/1659a4b29a2e8d7756d3949d9d528a865088193a/05-knowledge/results/heraclitus_binary_form_frobenius_interpolation_height_clock_20261212.md). For a degree-d binary form over F_p put q=p^h and Δ(h)=dq−dim F_p[X,Y]/(X^q,Y^q,F). Let m be the least common multiple of the degrees of the distinct irreducible projective factors, with a possible root at infinity counted as degree one.

**Period bound.** Once q≥max(d−1, maximum root multiplicity), Δ has period dividing m, including for repeated roots.

**Full period.** If the form is squarefree and has at least three distinct F_p-rational roots, its least eventual period is exactly m. More precisely, Δ(h)=d−1 exactly when m divides h, in the interpolation range.

Consequently every positive integer occurs as an eventual period. If g(d) is the largest order of a permutation on d letters and P(d) is the largest eventual period of a degree-d binary form over any prime field, then for d≥3,

    g(d−3) ≤ P(d) ≤ g(d),  with g(0)=1.

These are lengths for the homogeneous normal form, not higher Smith exponents.

## Why multiplicity cannot lengthen the clock

Over the splitting field F_(p^m), choose a homogeneous representative (a_i,b_i) and a transverse vector (c_i,e_i) at each projective root i. To compute the congruence in degree q+j, test a polynomial X^q A+Y^q B (A,B of degree j) on (X,Y)=(a_i+εc_i,b_i+εe_i) modulo ε^(multiplicity at i). For q at least that multiplicity the test becomes exactly

    a_i^q A(a_i+εc_i,b_i+εe_i) + b_i^q B(a_i+εc_i,b_i+εe_i) = 0.

The tests are identical when h changes by m because the two Frobenius coefficients repeat. This is a homogeneous argument and does not assume there is an F_p-affine chart avoiding every root. It shows that every degree-j syzygy rank, hence the deficit, repeats. The possible early boundary before Frobenius kills the nilpotent part is not included in the period assertion.

## Why three marks prevent any shortening

In the squarefree case the smaller interpolation degree a satisfies 0≤a≤floor(d/2), and Δ=a(d−a). Degree zero is impossible with three distinct roots. A degree-one solution must consist of independent linear forms: otherwise the ratio is constant off their common zero, incompatible with two remaining distinct Frobenius images. An independent pair is a projective transformation taking every root to its Frobenius^h image. At the three rational marks it fixes three points individually, so it is the identity. Such an interpolant exists exactly when Frobenius^h fixes every root, which is equivalent to m | h. Thus the unique smallest deficit d−1 occurs precisely on multiples of m, so the complete deficit sequence cannot have a smaller eventual period.

For the upper degree bound, the distinct factors use at most d letters of a cycle partition; pad by fixed points. For the lower bound, take a cycle partition attaining g(d−3), keep one irreducible polynomial of each needed degree >1 over a sufficiently large prime field, and pad the residual degree with distinct linear factors, at least three. This supplies the prescribed least common multiple without requiring multiple irreducibles of any degree. A single irreducible of degree m with three anchors gives every m≥2; m=1 is immediate.

## Example and replay

Over F_5, the three anchors 0,1,2 together with the irreducibles T²+2 and T³+T+1 give degree eight and period six. Neither nonlinear polynomial has a root in F_5, which proves irreducibility in these degrees. For h=1,…,6 the interpolation deficits are 15,16,15,16,16,7, repeating thereafter. The length formula applies from h=2 (when q≥d−1); the h=1 entry is only the interpolation computation. A plain evaluation matrix on the quotient tests the degree bound without syzygy reduction.

```js
const p=5,M=x=>((x%p)+p)%p;
function mul(a,b){const c=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]=M(c[i+j]+a[i]*b[j]);return c;}
const f=[[0,1],[-1,1],[-2,1],[2,0,1],[1,1,0,1]].reduce(mul),d=f.length-1;
const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a;};
function rem(a){a=a.slice();for(let i=a.length-1;i>=d;i--)for(let j=0,c=a[i];j<=d;j++)a[i-d+j]=M(a[i-d+j]-c*f[j]);return a.slice(0,d);}
function rank(rows){
 let B=[];for(let v of rows){v=Array.from({length:d},(_,i)=>v[i]||0);for(let k=0;k<d;k++){if(!v[k])continue;if(!B[k]){let g=1;while(M(g*v[k])!==1)g++;B[k]=v.map(x=>M(x*g));break;}let c=v[k];for(let j=k;j<d;j++)v[j]=M(v[j]-c*B[k][j]);}}return B.filter(Boolean).length;
}
let R=[0,1],out=[];
for(let h=1;h<=12;h++){
 const old=R;R=[1];for(let i=0;i<p;i++)R=rem(mul(R,old));
 let a=0;
 for(;;a++){const rows=[];for(let j=0;j<=a;j++){
  rows.push(Array(j).fill(0).concat(1));rows.push(rem(Array(j).fill(0).concat(R)));
 }if(rank(rows)<rows.length)break;}
 out.push(a*(d-a));
}
console.log({d,out});
```

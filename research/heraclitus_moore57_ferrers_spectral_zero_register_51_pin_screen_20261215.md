# The forced zero register tightens the conditional 51-move Moore screen

Follow the [conditional pair-design repair bound](https://github.com/eliottcassidy2000/math/blob/98fc393cfcc4ae1e48c0e13332d0fd7797b3acac/research/heraclitus_moore57_ferrers_pair_design_51_to_56_pins_20261215.md), the [rooted branch matching screen](https://github.com/eliottcassidy2000/math/blob/6c8ce42d2127b4657c0946c4255f07911281e6bf/research/moore-57-ferrers-48-to-56-pin-bound.md#follow-up-5156-with-an-all-moved-requirement-at-51), and the [three-path spectral size cap](https://github.com/eliottcassidy2000/math/blob/5ce0de0f94f7e17dadea089f062298c8c9513176/research/ramanujan_moore_57_ferrers_spectral_pin_lower_bound.md). At budget 51, only all-moved candidates remain, and the additional screen below forces **802–844 surviving sites** and **maximum moved-neighborhood overlap between 5 and 14**. These are necessary profile bounds, not realizability claims. All the conditions still admit pentagons.

## Exact spectral second moment with marked zeros

Let A be the adjacency matrix of the hypothetical graph, let R be the set of r survivors, and set x=1_R, y=(A+8I)x. The eigenvalues of A are 57,7,−8, since A²=56I−A+J. Directly,
```
(A+8I)² = 15(A+8I)+J,
sum y =65r,
sum y² = 15r(b_R+8)+r²,
```
where b_R is average internal degree. Crucially each moved vertex v is a **known zero** of y, since neither it nor any of its neighbors survives. Thus the integer sum 65r is distributed on at most n'=3250−m unmarked sites. Write 65r=n'a+e, 0≤e<n'. The sum of squares is at least (n'−e)a²+e(a+1)²: moving one unit from an entry at least two larger to a smaller entry strictly decreases the sum of squares. It follows that
```
b_R ≥ ((n'−e)a²+e(a+1)²−r²)/(15r) − 8.
```
This is more than the least-eigenvalue first moment; forgetting which entries must vanish loses the extra constraint. The connection to Ferrers is explicit: mark the empty sites in the companion read before minimizing its integer second moment.

## Exact replay with the existing degree, matching and design tests

Notation: k=m+u=51; q=r+u−3250+58m is overlap credit; t is largest block. For m≥2 the same incidence dictionary gives q t≥m(m−1), and q≥(t−1)+t(m−t) by the named cross pairs. A full block forces q=m−1. If 56−2(m−t)−u≥2, in a root pencil for a largest block at least 57−k branch centers survive. Any two surviving branches have at least two of their perfect-matching edges left, giving an induced hexagon. The spectral cap r≤917 also follows by combining b_R≥r/50−8 with the three-path bound. For m=0 or 1 the conventions below handle the empty pair design.

Use the largest of the minimum degree, overlap-credit average degree, and new second-moment average degree bounds. The three-path inequality is b(b−1)²+b≤r−1; no girth-seven theorem is used. Clear denominators using D=15r. The verified exact replay is:

```js
const seen = [], k=51;
for(let m=0;m<=k;m++){
 const u=k-m, N=3250-m;
 for(let t=(m<2?m:2);t<=m;t++){
  if(t>0 && 56-2*(m-t)-u>=2) continue;
  for(let q=Math.max(0,m-1);q<=m*(m-1)/2;q++){
   if(t*q<m*(m-1) || q<(t-1)+t*(m-t) || (m>=2 && t===m && q!==m-1))continue;
   const r=3250-58*m-u+q;
   if(r<=0 || r>917)continue;
   const a=Math.floor(65*r/N), e=65*r-N*a;
   const B=BigInt(Math.max(15*r*(57-k),
       15*((57-m)*r+(57-k)*q-57*u),
       N*a*a+(2*a+1)*e-r*r-120*r));
   const D=BigInt(15*r);
   if(B*(B-D)**2n+B*D**2n <= (BigInt(r)-1n)*D**3n)
      seen.push([m,u,t,q,r]);
  }
 }
}
const values=j=>[...new Set(seen.map(row=>row[j]))].sort((a,b)=>a-b);
console.log(values(0),values(1),values(2),values(3),values(4));
// m=51 only; u=0 only; t=5..14; q=510..552; r=802..844.
```

The fractions are bounded without transitivity, without last-digit approximation, and without claiming these profiles can occur in an actual Moore graph. A named second moment of the survivors is the next available constraint: its inside and outside masses are separately fixed once the internal average degree is fixed.

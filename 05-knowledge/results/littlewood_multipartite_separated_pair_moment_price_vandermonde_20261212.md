# A Vandermonde price for hiding moments across any number of separated pairs

December 12, 2026. [Hardy's sharp three-pair bound](https://github.com/eliottcassidy2000/math/commit/b6ff48db8c805aa27e9ecc983652d84aa1a44dd6) quantifies the first visible moment when a three-pair trade hides the cubic. For any number of pairs, a common numerical separation between the old and new pair intervals gives an exact positive determinant formula for that first visible moment. This adds a quantitative result to the arbitrary-cut reconstruction theorem.

## Statement

Fix h ordered pair centers c₁<···<cₕ. Compare radii r_i,s_i≥0, and put w_i=r_i²−s_i² and I_i=[c_i−max(r_i,s_i), c_i+max(r_i,s_i)]. Assume the intervals I_i are strictly disjoint and ordered; this is a **common separator** condition, stronger than pair ordering in each list separately. Suppose the power sums p₂ through pₕ agree (p₁ is automatic). For a nontrivial trade let D be its signed difference of p_(h+1), old minus new. Then every w_i is nonzero, the w_i alternate signs, and
```
sign(D/w_i) = (−1)^(h+i),
h(h+1) ∏_(j≠i) gap(I_i,I_j) ≤ |D/w_i| ≤ h(h+1) ∏_(j≠i) far(I_i,I_j).
```
Here gap is the minimum distance between the two intervals, far the maximum; the indexing begins at 1. Thus no nonzero trade can hide the next moment. All factors have units of length, and w_i has units of length squared.

## The tilted Vandermonde formula

For pair i use the signed hinge difference
```
F_i(t)=(r_i−|t−c_i|)_+−(s_i−|t−c_i|)_+.
```
It has constant sign, integral w_i and support I_i. For w_i≠0 let μ_i have density F_i/w_i; for w_i=0 use a point mass at c_i. If X_i are independent with these laws, twice integrating the piecewise-linear hinges gives
```
p_d(old)−p_d(new) = d(d−1) Σ_i w_i E[X_i^(d−2)].
```

Form the matrix with column i equal to the moments of X_i of degree 0 through h−1. Multilinearity and independence give its determinant A=E[∏_(i<j)(X_j−X_i)]. The minor A_i obtained by dropping column i and the last row is the analogous expected Vandermonde on the other h−1 variables. Strict separation makes them all positive. The vanished low moments put w in the nullspace of the first h−1 rows, so by cofactor expansion
```
D/[h(h+1)w_i] = (−1)^(h+i) A/A_i.
```
The ratio A/A_i is the expectation of ∏_(j≠i)|X_j−X_i| under the joint law tilted by the Vandermonde on the variables other than i, normalized by A_i. All tilt weights are positive; bounding each distance by its endpoint interval distances proves both inequalities. Taking h=1 uses empty products and agrees with D=2w₁.

As all radii shrink with distinct fixed centers, both normalized bounds tend to ∏_(j≠i)|c_j−c_i|. Nontrivial matched-low-moment trades exist arbitrarily close to zero radii over the reals: use squared radii as variables. At zero the derivative rows of p₂,…,pₕ are nonzero scalar multiples of evaluations of 1,c,…,c^(h−2). They keep full rank at nearby strictly positive vectors, and the inverse/implicit function theorem supplies nonconstant local level curves there. Thus this common-separator result gives the actual leading coefficient when the pair radii shrink, not just a nonzero bound. It does not replace Hardy's sharper three-pair estimate when the common separation is small or the combined intervals overlap.

## Exact examples

The test checks the explicit three-pair and [five-pair](https://github.com/eliottcassidy2000/math/blob/093a4ecc056cf14d2e4b9d5ece715ca545ce02d6/05-knowledge/results/hadamard_multipartite_integer_p4_all_supports_p5_five_pairs_20261212.md) integer trades, using integer powers and interval endpoints. It checks the sign and both bounds for each pair.

```js
function verify(){
const cases=[
 [[10,30,50],[5,2,5],[3,6,3]],
 [[10,30,50,70,90],[3,2,7,2,3],[1,6,1,6,1]]
];
const prod=p=>p.reduce((a,b)=>a*b,1n);
for(const [c,r,s] of cases){
 const h=c.length,M=r.map((x,i)=>Math.max(x,s[i]));
 const sumPower=(d,v)=>c.reduce((a,x,i)=>a+BigInt(x-v[i])**BigInt(d)+BigInt(x+v[i])**BigInt(d),0n);
 for(let d=1;d<=h;d++)if(sumPower(d,r)!==sumPower(d,s))throw Error("retained moment");
 const error=sumPower(h+1,r)-sumPower(h+1,s);
 if(!error)throw Error("missing last moment");
 const abs=x=>x<0n?-x:x;
 for(let i=0;i<h;i++){
  const w=BigInt(r[i]**2-s[i]**2),J=c.map((_,j)=>j).filter(j=>j!==i);
  const g=J.map(j=>BigInt(Math.abs(c[i]-c[j])-M[i]-M[j]));
  const G=J.map(j=>BigInt(Math.abs(c[i]-c[j])+M[i]+M[j]));
  if(g.some(x=>x<=0n)||error*w*BigInt((-1)**(h+i+1))<=0n)throw Error("sign or separation");
  if(abs(error)<BigInt(h*(h+1))*abs(w)*prod(g)||abs(error)>BigInt(h*(h+1))*abs(w)*prod(G))
   throw Error("bound");
 }
}
return cases.length;
}
console.log(verify());
```

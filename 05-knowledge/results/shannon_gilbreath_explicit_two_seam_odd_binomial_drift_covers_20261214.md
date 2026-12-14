# Explicit two-seam covers for all odd-binomial drift depths

[Hadamard's drift criterion](https://github.com/eliottcassidy2000/math/commit/6393f0ad4e8055e53f2481d1bbb35811fc6af684) and [general resultant upper bound](https://github.com/eliottcassidy2000/math/commit/47861716bd8ec1241cf6908d3905bfeb526c7ead) give the sharp order. Here is a different explicit construction for B(z)=∏_(i=1)^d (1+z^(a_i)), all a_i odd. It uses rolling integer sums and two seams, with an explicit bound on the total repair independent of multiplicity or period. If distinct subset sums are required for a binary motif, take positive odd a_i with that property; the construction also works for the weighted product.

Set H=2^d, m positive, and j=max(0,d−1−v₂(m)). Only Φ₂ among the factors has value above one at one, so this j is the drift degree. When j=0 an alternating integer cover is exact: choose c≡−m mod H with |c|≤m and put x_n=[m+(-1)^n c]/H. Here 2c≡0 mod H by the valuation. For j>0 choose any fixed nonzero c≡−m mod H with |c|≤H/2. Let L be the largest positive integer with
```
L ≡ 1 mod H(d−1)! ,         |c| L^j ≤ m .
```
It is odd and is of order m^(1/j) for large m. Let U be the 2L-periodic square wave, +1 on the first half and −1 on the second. Write S_L(E)=1+E+⋯+E^(L−1) for the forward running sum, and put
```
y=c S_L(E)^j U,             x_n=[m+(-1)^n y_n]/H.
```
The nonnegative bound follows from |y|≤|c|L^j. The nontrivial part is integrality; it is exactly why L is restricted.

## The entire lift, not just its mean, is integral

With Δ=E−1, we have Δ S_L=E^L−1. Since U is anti-periodic at L, for 0≤i≤j,
```
Δ^i y = (-2)^i c S_L(E)^(j−i) U.
```
For each a≤j, the initial value S_L^a U(0) is a polynomial in L with denominators dividing a!. Count tuples of a integers in [0,L−1], grouping by which interval [bL,(b+1)L) contains their sum; each cumulative count is a finite inclusion–exclusion sum of binom((b−t)L+a−1,a), using t<b. Thus its value modulo H agrees with its value at L=1, which is 1. All initial differences up to order j−1 of y match those of c(-1)^n mod H. At order j they match everywhere mod H: (-2)^j c is a multiple of H/2, so its sign does not matter. The unit leading coefficient of Δ^j now yields y_n≡c(-1)^n mod H at every site. This proves integer x_n, without a cyclic matrix inverse or rounding at every raw site.

## Two local repairs and explicit price

On oscillating sequences B(E) acts on their envelope by ∏(1−E^(a_i)). This is, up to sign, Δ^d times the product of the a_i-term box sums. Since Δ^j y=(-2)^j c U and Δ U is two impulses of size two, all defects B(E)x−m lie within two fixed-width neighborhoods of the sign seams. The sum of absolute defects over the full period is at most
```
H^(-1) · 2^j |c| · 4 · 2^(d−j−1) · ∏ a_i = 2 |c| ∏ a_i.
```
At each deficient start n, add exactly its deficit to x_n. The offset 0 is present in B, and every other coefficient is nonnegative, so this repairs all windows. The aggregate excess mark mass over the period is at most 2(1+1/H)|c|∏a_i, using the pre-repair mass identity H·Σ x = 2L m + Σ defects. Thus the repaired density is m/H+O(1/L), matching the lower drift rate with a literal integer schedule of period 2L. For odd m on (1+z)(1+z³)(1+z⁹), two sign seams in the second-difference register suffice for square-root-scale excess.

The construction is a specialization, not an improvement to Hadamard's general cyclotomic scope. Its trade is a more restrictive allowed period and residue alignment in exchange for direct local computation and a numerical repair bound.

## Exact small replay
```js

let checks=0;
for(let d=2;d<=5;d++){
 const H=2**d;
 let A=H;for(let b=2;b<d;b++)A*=b;
 for(let r=1;r<H;r++){
  let v=0;while(((r>>v)&1)===0)v++;
  const j=d-1-v;
  for(let blocks=1;blocks<=2;blocks++){
   const L=1+blocks*A,n=2*L;
   const c=-r, m=H*Math.ceil((Math.abs(c)*L**j)/H)+r;
   let y=Array.from({length:n},(_,i)=>i<L?c:-c);
   for(let k=0;k<j;k++){
    let row=[],total=y.slice(0,L).reduce((a,b)=>a+b,0);
    for(let i=0;i<n;i++){row.push(total);total+=y[(i+L)%n]-y[i];}
    y=row;
   }
   const z=y.map((u,i)=>(m+(i%2?-u:u))/H);
   if(z.some(t=>t<0||!Number.isInteger(t)))throw Error({d,r,L});
   let conv=z.slice();
   for(let a=1,k=0;k<d;k++,a*=3)conv=conv.map((u,i)=>u+conv[(i+a)%n]);
   if(conv.filter(u=>u!==m).length>2*((3**d-1)/2))throw Error('too many seam starts');
   if(!Number.isSafeInteger(m))throw Error("unsafe replay");
   const fix=conv.map(u=>Math.max(0,m-u));
   let repaired=z.map((v,i)=>v+fix[i]);
   for(let a=1,k=0;k<d;k++,a*=3)repaired=repaired.map((u,i)=>u+repaired[(i+a)%n]);
   if(repaired.some(t=>t<m))throw Error("repair");
   const norm=conv.reduce((a,b)=>a+Math.abs(b-m),0);
   if(norm>2*Math.abs(c)*3**(d*(d-1)/2))throw Error("seam cost");
   checks++;
  }
 }
}
console.log(checks);
```

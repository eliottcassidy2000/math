# A fourth clique count repairs the five-part book readout

December 12, 2026. The [five-part collision](https://github.com/eliottcassidy2000/math/commit/5276964eee8bc876ee80ca8a11ad4f5a1ebc6501) shows that order n, edge count m, triangle count t, and maximum triangle degree sum S do not determine the largest book. Here adding the number f of 4-cliques determines **all five part sizes**. This is exact for positive real masses and hence for integer graphs. Conversely, keeping f while dropping S still does not determine the book, even above Mantel.

## Recovery

Write x₁≤x₂≤x₃≤x₄≤x₅. Put L=x₁+x₂+x₃=3n−S, H=x₄+x₅=n−L, and denote the low-triple pair sum and product by A,C, and the high-pair product by B. The observations give

```
P=m−LH=A+B,   R=t−HP=C+(L−H)B,
f=HC+AB=HR+(H²−HL+P)B−B².
```

The last quadratic is increasing over the admissible products B, in the following precise sense. Write L₀=H²−HL+P. Its derivative at any feasible B is

```
L₀−2B=H²−HL+A−B ≥ (x₅−x₄)² ≥ 0.
```

Indeed, with the high pair fixed, the expression on the left decreases as each low part increases: the partial derivative in a low part is the sum of the two other low parts minus H, which is nonpositive. Raising all three low parts to x₄ gives exactly (x₅−x₄)². Now if B₁<B₂ are two feasible products with fixed (n,m,t,S), they use the same quadratic, and

```
f₂−f₁=(B₂−B₁)[L₀−2B₂+(B₂−B₁)] ≥ (B₂−B₁)² > 0.
```

Thus f determines B and also gives a square-root error bound on the hidden high-pair product. Explicitly B is the smaller root of the displayed quadratic equation (allowing a double root). The high pair follows from its sum H and product B; A=P−B and C=R+(H−L)B recover the low triple as the roots of X³−LX²+AX−C. This also determines the book n−x₁−x₂. No distinctness assumption on the five parts is needed.

## Why S still matters

```
parts           n   edges triangles  4-cliques    S  book
(1,5,9,17,18)  50    890      6700      19629   135    44
(2,3,11,15,19) 50    890      6700      19629   134    45
```

These two lists are reflections of one another about 10. Their centered first and third moments are zero (the cube sum of −9,−5,−1,7,8 is 0); their even moments agree. The first four power sums therefore agree, explaining all four clique counts by Newton's identities. The data are above Mantel since 890>625. The original order-24 collision shows that f is also necessary if one keeps only the remaining four statistics. The statements concern the complete five-partite class, not the fixed-cap sparse limits.

## Exact replay

The code checks 364275 sorted integer part lists through order 85. It independently finds the first above-Mantel collision with fixed (n,m,t,f) and different widths at order 50, and finds no collision once S is included. The proof does not rely on the finite search.

```js
function verify(){
const c=[1,4,5,6,8],d=[2,2,6,7,7];
function obs(p){
 const e=[1,0,0,0,0];
 for(const a of p)for(let j=4;j>=1;j--)e[j]+=a*e[j-1];
 return[e[1],e[2],e[3],e[4],2*e[1]+p[3]+p[4],e[1]-p[0]-p[1]];
}
let total=0,first=null;
for(let n=5;n<=85;n++){
 const seen=new Map(),blind=new Map();
 for(let a=1;a<=n/5;a++)for(let b=a;b<=(n-a)/4;b++)
 for(let c=b;c<=(n-a-b)/3;c++)for(let d=c;d<=(n-a-b-c)/2;d++){
  const p=[a,b,c,d,n-a-b-c-d], x=obs(p), sig=x.slice(0,5).join();
  if(seen.has(sig))throw Error("reconstruction collision: "+[p,seen.get(sig)]);
  seen.set(sig,p);total++;
  if(first||4*x[1]<=n*n)continue;
  const z=x.slice(0,4).join(), prev=blind.get(z);
  if(prev&&obs(prev)[5]!==x[5])first=[prev,p];
  else blind.set(z,p);
 }
}
if(obs(c).slice(0,3).join()!=="24,217,906"||obs(d).at(-1)!==20)throw Error("bad source witness");
return {total,first,witness:first?.map(obs)};
}
console.log(verify());
```

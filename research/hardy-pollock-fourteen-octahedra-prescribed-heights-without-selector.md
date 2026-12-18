# Fourteen distinct octahedra cover the prescribed tail without an extra slot

The [fourteen-slot fixed-moment construction](https://github.com/eliottcassidy2000/math/blob/b61d4836abcad65c055fbdd2186bf34d71fdecfb/research/pollock-fixed-fourteen-slot-distinct-cubic-intervals.md) covers a tetrahedral tail. Its octahedral transfer alone reaches only even totals: its index sum S is even and O_x=4F(x)+x for F(x)=(x³−x)/6. Here a half-centered moving pair supplies the missing odd residues **in the same slot budget**. Every sufficiently large prescribed integer is therefore a sum of **fourteen distinct positive octahedral numbers**. This is a specific fixed-moment construction, not a claim of best unrestricted asymptotic bound and not seven-term Pollock.

## The odd branch

Take a sufficiently large even H; let m=24H or 24H+1, d=4H+2 and R=328H². Use one moving pair at indices m+d−t,m+d+1+t for 0≤t≤H, three reflected pairs at center m+1, and three at center m. Let their squared offsets sum to η and R−t(t+1)−η respectively. The moving pair changes the square moment by 2t(t+1) relative to t=0. Thus S and Q are both fixed:
```
S=14m+2d+7,
Q=(m+d)²+(m+d+1)²+6(m+1)²+6m²+2R.
```
Its tetrahedral total is C+J(t)+η, where C is the baseline F-total plus mR and J(t)=(2d+1)t(t+1)/2. The coefficient 2d+1 is 5 mod 8. Both ternary norms lie on the scale H² when 140H²≤η≤300H². To reach each output residue j mod 8, the table below lists t mod 16, η mod 8 and the balancing norm mod 8, respectively:
```
[[1,3,3],[3,3,1],[0,2,6],[0,3,5],[2,5,5],[0,5,3],[0,6,2],[3,1,3]]
```
All norms avoid 0,4,7 mod 8. Advancing t by 16 increases J by at most (8H+5)(16H+136), less than 160H²−8 once H is large. The η progression has width at least 160H²−14. In fact with t+16≤H the bound drops to (8H+5)(16H−120), so all adjoining intervals in that residue overlap or touch. The first t is at most 15 and the last is at least H−15. Thus each residue is filled throughout
```
[C+141H², C+J(H−16)+299H²].
```
This gives an interval of length 4H³+O(H²) with odd S.

## Distinctness and the prescribed target

The classical [three-square representation lower bound from the class number formula and Siegel's theorem](https://www.epfl.ch/labs/tan/wp-content/uploads/2018/10/Parkcitylectures.pdf#page=95) gives r₃(N) ≫_ε N^(1/2−ε) for the five admissible residues above. Forbidding a bounded number of magnitudes removes O_ε(N^ε) representations by the two-square divisor bound, including the trivial zero residual separately. Repeated magnitudes also remove O_ε(N^ε), this time using the count for 2x²+y²=N from factorization in the norm-Euclidean ring Z[√−2] (round each coordinate to get residual norm at most 3/4). Choose the fine ternary vector first, avoiding the moving pair and zero, then the balancing vector avoiding all previously used indices. The square-radius bound puts all offsets below 19H, so all indices are positive and every reflected pair stays distinct. This yields an ineffective sufficiently-large cutoff, not a finite enumeration of exceptions.

Transfer the fixed-moment interval using O_x=4F(x)+x. Its totals fill one step-four interval, at the residue S mod 4. The two choices m=24H,24H+1 differ in S by 14, so they give both odd residues; the even-centered original does the same for both even residues by shifting its center by one. For each of the four choices the initial endpoint is a cubic polynomial in the even H with positive leading coefficient, and the gaps between consecutive initial endpoints are O(H²). The step-four intervals have length in their own residue ≫H³ and therefore overlap eventually. Their union covers all sufficiently large prescribed targets without the extra selector slot.

## Exact residue and interval replay (Node.js)

```js
const tab=[[1,3,3],[3,3,1],[0,2,6],[0,3,5],[2,5,5],[0,5,3],[0,6,2],[3,1,3]],A=[1,2,3,5,6],mod=x=>(x%8+8)%8;
const U=t=>t*(t+1);
let joins=0;
for(let H=100;H<=500;H+=2){
 const d=4*H+2,R=328*H*H,J=t=>(2*d+1)*U(t)/2;
 for(let j=0;j<8;j++){
  const [t,e,b]=tab[j];
  if(mod(J(t)+e)!==j||mod(R-U(t)-e)!==b||!A.includes(e)||!A.includes(b))throw Error("table");
  const lo=140*H*H+mod(e-140*H*H),hi=300*H*H-mod(300*H*H-e);
  let end=J(t)+hi;
  if(J(t)+lo>141*H*H||R-U(H)-hi<=0)throw Error("lower endpoint");
  for(let u=t+16;u<=H;u+=16){if(J(u)+lo>end+8)throw Error("gap");end=J(u)+hi;joins++;}
  if(end<J(H-16)+299*H*H)throw Error("upper endpoint");
 }
}
console.log({joins});
```

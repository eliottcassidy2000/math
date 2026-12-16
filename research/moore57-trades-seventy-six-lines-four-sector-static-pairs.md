# Full static-pair conservation raises the Moore grid trade floor to 76 lines

This concerns **two different completed degree-57 Moore grids on the same labeled cells and both axes**, not whether a first grid exists. Combining the [73-line reciprocal witness bound](https://github.com/eliottcassidy2000/math/blob/e6d12e2f2343e38c7002c0c5064ce362df6ef0de/research/gauss-moore57-trade-73-lines-minimum-gain-reciprocity.md) and [Hadamard's static pair charge](https://github.com/eliottcassidy2000/math/blob/main/research/moore57-grid-trade-seventy-three-static-neighbor-pairs.md), the total changed row-plus-column count is at least **76**. The only profiles at 76 not excluded here are (36,40), (37,39), (38,38), up to transpose; their minimum gain is 26 or 27. The improvement comes from charging the static pairs seen by **unchanged centers too**, keeping separate the four geometric sectors of centers.

## The exact four-sector budget

Write R≤C for the changed row/column counts and U=56−R, V=56−C, T=U+V. Let S be the static U×V rectangle and N=UV. Fix one of the two grid adjacency matrices H. For each grid vertex v put d(v)=|N_H(v)∩S|, and write h=Σ_(v∈S)d(v)=2e_H(S). The sum of d over the four sectors is exactly
```
static rectangle (size N):              h
unchanged rows, affected columns (UC):  N(U−1)−h
affected rows, unchanged columns (RV):  N(V−1)−h
affected rectangle (RC):               N(57−T)+h.
```
Indeed a static site has one neighbor per other row and one per other column. Sum over S and use inclusion-exclusion for the overlaps. In particular h is even and 0≤h≤N max(0,min(U,V)−1).

Every pair of S-sites in different rows and columns either forms an edge or has one grid common neighbor, by H²+H=56I+J−R_rows−C_cols. A pair on a shared line has neither. That gives the exact, all-center identity
```
Σ_all v d(v)(d(v)−1) + h = N(U−1)(V−1).
```
This differs from simply counting pairs charged to changed centers: neither the static rectangle itself, nor either stripe, nor the unchanged part of the affected rectangle can donate its pairs for free.

Let s be the minimum gain. Each changed cell has d(v)≥ell=max(0,T+s−55). For a sector of b sites with prescribed sum a, the least possible Σd(d−1) is F(a,b), achieved by entries differing by at most one. If a sector contains at least n sites where d≥ell, use a lower bound by specifying just n. If ell is above the sector mean, its exact minimum under this sole extra constraint is F(n ell,n)+F(a−n ell,b−n): by convexity an optimizer can take the designated n entries equal to ell. This is impossible if n ell>a. If ell is at or below the mean, the unconstrained bound F(a,b) suffices.

## Better changed-cell count before testing the sectors

The graph of **gained edges only** on changed sites has degree at least s, girth at least five, and no off-diagonal one- or two-step route between changed sites sharing an actual row or column. If the changed site count is n, sum the distinct one- and two-step destinations from all n sites. The gain graph contributes a total Σ(degree²)≥ns². If a_i and b_j are the changed row and column populations, the total possible ordered pairs is n(n+1)−Σa_i²−Σb_j². Thus
```
n(n+1)−[F(n,R)+n]−[F(n,C)+n] ≥ ns².
```
The least n satisfying this and n≥s²+1 is the input to the sector lower bound. This charge uses only the changed graph and the marked line exclusions, not an assumed fill density in the affected rectangle.

## Finite boundary replay

The following uses only the cited integrality bounds and the two equations above. In particular it does not search for or assume an actual completion.
```js
const F=(a,b)=>{
 if(a<0)return Infinity;
 if(b===0)return a===0?0:Infinity;
 const q=Math.floor(a/b),u=a%b;
 return b*q*(q-1)+2*q*u;
};
const boundary=[];
for(let R=30;R<=38;R++){
 for(let C=R;C<=Math.min(56,76-R);C++){
  const U=56-R,V=56-C,T=U+V,N=U*V,W=N*(U-1)*(V-1);
  const admissible=[];
  for(let s=Math.max(U,V)+2;s<R;s++){
   const ell=Math.max(0,T+s-55);
   if(s*Math.max(0,T+2-s,ell)+ell>N)continue;
   let n=s*s+1;
   while(n<=R*C&&n*(n-1)-F(n,R)-F(n,C)<n*s*s)n++;
   if(n>R*C)continue;
   const hs=[];
   for(let h=0;h<=N*Math.max(0,Math.min(U,V)-1);h+=2){
    const a=N*(57-T)+h;
    if(n*ell>a)continue;
    const active=ell*R*C>a?F(n*ell,n)+F(a-n*ell,R*C-n):F(a,R*C);
    if(F(h,N)+F(N*(U-1)-h,U*C)+F(N*(V-1)-h,V*R)+active+h<=W)hs.push(h);
   }
   if(hs.length)admissible.push([s,n,hs[0],hs.at(-1)]);
  }
  if(admissible.length)boundary.push([R,C,admissible]);
 }
}
const expected=[[36,40,[[26,713,866,2636],[27,769,1714,2186]]],
 [37,39,[[26,713,864,2688],[27,769,1600,2288]]],
 [38,38,[[26,713,864,2706],[27,769,1576,2318]]]];
if(JSON.stringify(boundary)!==JSON.stringify(expected))throw Error(JSON.stringify(boundary));
```
The h entries in the table are the smallest and largest passing the displayed arithmetic for that profile, not a claim that every interior h is attainable. R≥39 already gives R+C≥78; the earlier separate-line bound excludes R<30.

## Archive transfers

- [Coupled unchanged-line witnesses](https://github.com/eliottcassidy2000/math/blob/9143f757d24e1b5e527132d197cf7efc6edc19d1/research/weil-moore57-grid-trade-coupled-unchanged-lines.md): the common rectangle gives exact intersection masses, here used for *every* center category.
- [Exact first chart repair](https://github.com/eliottcassidy2000/math/blob/35fb7b48d4e3725929749aa25064d74bced06036/research/gauss-moore57-exact-two-chart-gap-and-edge-exchanges.md): count pairs that share neither physical axis before applying a quadratic cost. Here adjacency itself consumes one pair and cannot be exchanged for a common-neighbor report.
- [Based proper-margin Smith quotient](https://github.com/eliottcassidy2000/math/blob/6d4b23eb0418b3063c1f49b371e2ed232b2f766c/research/gilbreath-based-margin-quotient-all-characteristic-smith.md): keeping two named margins makes a difference from pooling their raw counts. The four exact sector sums are the marked version of that move.

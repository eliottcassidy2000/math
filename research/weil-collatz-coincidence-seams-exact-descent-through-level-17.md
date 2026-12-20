# Exact finite sweep of the two Collatz coincidence seams through level 17

[Shannon's three-cut calculation](https://github.com/eliottcassidy2000/math/blob/9485e27e969d7e119da0468e252852e48684a858/research/shannon-collatz-three-rotating-cuts-ordered-slip-coincidence-height.md) gives two forms for simultaneous coarse and medium slippage. At source level ℓ the predecessor indices have the forms a_j=ℓ q_j or a_j=ℓ q_j+h_j on both rows j=0,1. At a step of parity e the destination predecessor index is b_j=a_j+q_j e−h_j. This note checks those **two seams**, not the full operating windows and not Levchenko's original all-position sweep.

I evaluated both rows' exact integer cut polynomials from [the pinned rotating-cut source, construction section](https://github.com/pml777/collatz-cycle-bound/blob/8a52c111209fc8af79cc27784ad9edc4ef925fd7/paper/grid_bound.tex) instead of approximating their logarithms. Every candidate for simultaneous slip with source level 0 through 17 either is absent or falls below D=2^71. The exact finite replay checks **757,864** source labels, with longest first descent **512** shortcut steps and largest orbit value of **142** bits. Thus any simultaneous slip in a cycle remaining above the verified floor must use source cut level at least **18**. The noncoincident case and the existence of a cycle remain unresolved.

## Why the enumeration covers the seam

Let X=4x+1 for the source and write C_j(a) for W times the cut in X-coordinates. For parity e, the next X is 3^e(X+1)/2. Regardless of whether the candidate slips in the third row, simultaneous coarse and medium slippage requires
```
C_j(a_j) < WX,
W 3^e (X+1) ≤ 2 C_j(b_j)       for both j=0,1.
```
For fixed seam, level and parity, intersect those two strict lower bounds and two upper bounds. In integers, the lower bound from a row is floor(C_j(a_j)/W)+1 and the upper bound is floor(2C_j(b_j)/(W3^e))−1. Enumerate their intersection with X≡1+4e mod 8, then require x≥D. If b_j is negative the corresponding cut is below the floor and cannot follow a cycle remaining there. The replay evaluates the exact fixed-point seed operations and uses only single shortcut steps to find the first descent. It is harmless that the interval test may retain states where another requirement on a cycle fails: every retained state is checked for descent.

At level 6 there are just three labels. With C=4D·3^6, the first seam has X=C+1 and descends in 10 shortcut steps. The second seam has X=2C−3 or 2C−7. Those two labels first merge after 74 steps at 4105800817065164536557866950177313822 and both first cross below the floor at step 269. This is a named join between trajectories, not just a collision of cut indices. The last four levels 14–17 have respectively 18,712; 56,138; 168,415; 505,245 labels.

The [Ferrers endpoint comparison](https://github.com/eliottcassidy2000/math/commit/f8f841dd1bcf8b4364ac8fafc0e9783de6f53a69), the [integer Collatz-27 clock](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf), and the [BSD interval-intersection audit](https://github.com/eliottcassidy2000/math/blob/66a5cbcb20ba6d5f0e3809bc0b192c6b72561b5f/research/weil-bsd-fused-weighted-chapter15-and-transfer-reference-audit.md) motivate retaining, respectively, the same endpoint across cuts, the residue of the actual integer state, and the difference between separately feasible reports and their common intersection.

## Replay

```js
const rows=(()=>{
const R=[
[217976794617n,137528045312n,1766847064787289313716944447676628225080522413450415828570008717337444372n],
[1411629234715n,890638885193n,1766847064779759393126774879283610802103658955537308274307072049129123079n],
[2605281674813n,1643749725074n,1766847064779129385258593127786162938468751752412763220316174582181123168n]
],W=1n<<52n,Z=1n<<240n,F=1n<<125n,D=1n<<71n;
const cut=(j,a)=>{
 const [q,h,seed]=R[j]; const l=a/q,i=a%q,u=i%8192n;
 let p=seed,m=Z;for(let b=i-u;b;b>>=1n){if(b&1n)m=m*p/Z;p=p*p/Z;}
 let z=0n,C=1n;for(let k=0n;k<=3n;k++){
  z+=C*(F*m/Z);m=m*(seed-Z)/Z;C=C*(u-k)/(k+1n);
 }
 return z*3n**l; // returns W times the cut in 4x+1 units
};
const T=x=>x%2n?(3n*x+1n)/2n:x/2n;
const all=[];for(let l=0n;l<=17n;l++){let total=0,stages=[],longest=0,maxBits=0,fail=[];
 for(const m of [0n,1n])for(const e of [0n,1n]){
  let low=0n,hi=1n<<200n;
  for(let j=0;j<2;j++){const [q,h]=R[j],a=l*q+m*h,b=a+q*e-h;if(b<0n){hi=-1n;break;}
   const A=cut(j,a)/W+1n,B=2n*cut(j,b)/(W*3n**e)-1n;
   if(A>low)low=A;if(B<hi)hi=B;
  }
  let count=0;
  low+=((1n+4n*e-low)%8n+8n)%8n;
  for(let X=low;X<=hi;X+=8n){
   let x=(X-1n)/4n;if(x<D)continue;count++;let z=x,L=0,peak=x;
   while(z>=D&&L<65536){z=T(z);if(z>peak)peak=z;L++;}
   if(z>=D)fail.push(String(x));longest=Math.max(longest,L);maxBits=Math.max(maxBits,peak.toString(2).length);
  }
  total+=count;stages.push(count);
 }
 all.push([String(l),total,stages,longest,maxBits,fail.length]);
}return all;
})();
const sum=rows.reduce((s,r)=>s+r[1],0);
const max=Math.max(...rows.map(r=>r[3])),bits=Math.max(...rows.map(r=>r[4]));
if(sum!==757864||max!==512||bits!==142||rows.some(r=>r[5]))throw Error("descent audit");
if(rows.slice(6).map(r=>r[1]).join()!=="3,8,26,77,231,693,2079,6237,18712,56138,168415,505245")throw Error("label census");
```

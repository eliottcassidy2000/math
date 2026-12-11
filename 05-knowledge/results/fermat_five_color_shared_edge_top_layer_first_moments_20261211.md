# The five shared-edge order-25 channels are mass and first moments

December 11, 2026. Follow-up to [Lagrange's exact Smith computation](https://github.com/eliottcassidy2000/math/commit/92e0bea188cb5a371f1c0ad0655fcd62f7bebba3) and [Neményi's independent integral recovery replay](https://github.com/eliottcassidy2000/math/commit/ce9e4e60b414e58719a055d616941a39d4f65ba4). Keep all triple marginals of x,y,z,w,x+y+z,x+2y+w over F₅. Replacing 2 by 3 gives a linearly equivalent bank. Let M be the integral span of its fiber indicators in Z^(F₅⁴), and Q the quotient. The existing exact computation gives Q ≅ (Z/5)^62 ⊕ (Z/25)^5.

**Theorem.** An integer histogram h satisfies 5h ∈ M if and only if its total mass and its four first moments vanish modulo 5. The map
     
    5[h] ↦ (Σ h(v), Σ h(v)v) mod 5
     
identifies 5Q with F₅⊕F₅⁴. Translation by a acts as (m,b) ↦ (m,b+ma). In particular the top layer is not five independent translation-invariant digits: its translation differences recover the four linear marks from the mass mark. Of ordinary cell reads, five suffice to span that layer precisely when their locations are affinely independent.

Dually, a rational histogram with denominator dividing 25 and with all triple reads integral has numerator modulo 5 an affine function of v. It has genuine denominator 25 precisely when this affine function is nonzero. Therefore at least 500 of the 625 cells of any denominator-25 numerator are not divisible by 5, and the bound is sharp. This is a support statement about the deepest denominator, not about the lower layer.

## Small polynomial certificates, not a second Smith computation

The twenty triples give fourteen distinct line directions D. A coefficient list below defines a quartic H and quintics G_i for i=1,2,3,4. Over F₅ the quartic takes value 1 on all D, and the quintic derivatives satisfy
     
    ∂_j G_i(d) = δ_ij(1−d_i^4) for d∈D.
     
These are finite jet interpolation conditions. They imply the five explicit Z/25-valued line-null functions 1+5H(v) and v_i^5+5G_i(v). In fact the sum over a+td of a mod-5 quartic selects minus its t⁴ coefficient, so the first function sums to 5−5H(d). The mod-5 sum of G_i on a line is minus D_a G_i(d); its t⁵ coefficient contributes zero. For integer lifts, fifth powers are unchanged mod 25 upon adding multiples of 5 to the input. Expanding the fifth power and summing t=0,…,4 leaves 5a_i(1−d_i^4) mod 25, since Σ t⁵=1300 and Σ t⁴=354. This is cancelled by the derivative term. The replay checks actual line sums independently of this expansion.

Each null function gives a functional Q→Z/25. Restricted to 5Q these five give exactly mass and first moments after dividing values by 5. Their independence follows by evaluating on 5 times the indicators of 0 and the four coordinate unit vectors. Lagrange's Smith list puts dimension five on 5Q, so these coordinates exhaust it. Conversely all reductions modulo 5 of Z/25-valued null functions are affine, because the reduction is determined by the restriction to 5Q. A nonconstant affine function has exactly 125 zeros and a nonzero constant has none. Any G_i lift attains the support bound; nonnegative numerators can be obtained by taking representatives from 0 through 24. The same affine description is coordinate-independent and hence transports to slope 3.

The finding is a finite, marked refinement of integral gluing: the unmarked Smith list counts obstructions, but its translation action identifies which geometric information survives. It does not assert such a coordinate for the analytic absolute-shtuka chart.

## Replay
Terms are [coefficient,"xyzw exponents"]. Only 14 × 125 × 5 line sums are needed to verify the five witness functions.

```js
const H=[[[1,"0004"],[1,"0040"],[2,"0103"],[1,"0130"],[1,"0400"],[1,"1003"],[1,"1030"],[4,"1300"],[3,"2200"],[1,"4000"]],[[4,"0203"],[1,"0230"],[2,"0302"],[4,"0320"],[1,"1004"],[1,"1040"],[3,"1103"],[4,"1130"],[2,"1202"],[3,"1220"],[1,"1400"],[3,"2003"],[3,"2030"],[3,"2102"],[4,"2120"],[2,"2300"],[1,"3200"]],[[1,"0104"],[1,"0140"],[4,"0203"],[2,"0230"],[4,"0302"],[1,"0320"],[2,"1103"],[2,"1130"],[4,"1202"],[2,"1220"],[1,"2102"],[1,"2120"],[4,"2300"],[4,"3200"],[1,"4100"]],[[1,"0014"],[4,"0023"],[3,"0113"],[3,"0122"],[2,"0212"],[3,"0320"],[1,"0410"],[1,"1013"],[4,"1022"],[1,"1112"],[1,"1130"],[4,"1310"],[3,"2030"],[1,"2120"],[3,"2210"],[1,"4010"]],[[4,"0032"],[1,"0041"],[2,"0122"],[4,"0203"],[3,"0212"],[1,"0302"],[1,"0311"],[1,"0401"],[4,"1022"],[1,"1031"],[4,"1103"],[2,"1112"],[4,"1301"],[3,"2003"],[4,"2102"],[3,"2201"],[1,"4001"]]];
const D=[[0,0,0,1],[0,0,1,0],[0,1,0,0],[0,1,0,3],[0,1,4,0],[0,1,4,3],[1,0,0,0],[1,0,0,4],[1,0,4,0],[1,0,4,4],[1,4,0,0],[1,2,0,0],[1,4,0,1],[1,2,2,0]];
const N=625, mod=(x,n)=>(x%n+n)%n;
const V=Array.from({length:N},(_,i)=>[0,1,2,3].map(j=>(i/5**j|0)%5));
const ports=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[0,0,0,1],[1,1,1,0],[1,2,0,1]];
const dot=(a,b)=>mod(a.reduce((s,x,j)=>s+x*b[j],0),5);
const expected=new Set();
for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)for(let c=b+1;c<6;c++){
  const K=V.filter(d=>d.find(x=>x)===1&&[a,b,c].every(i=>dot(ports[i],d)===0));
  if(K.length!==1)throw Error("not a line");
  expected.add(K[0].join(""));
}
if(expected.size!==14||D.length!==14||new Set(D.map(d=>d.join(""))).size!==14||
  D.some(d=>!expected.has(d.join(""))))throw Error("bad directions");
const val=(terms,v)=>mod(terms.reduce((s,[c,a])=>s+c*v.reduce((u,x,j)=>u*x**Number(a[j]),1),0),5);
const vals=V.map(v=>H.map((h,i)=>mod((i===0?1:v[i-1]**5)+5*val(h,v),25)));
const ix=v=>v.reduce((s,x,j)=>s+mod(x,5)*5**j,0);
let checks=0;
for(const d of D){const done=new Set();for(const a of V)if(!done.has(ix(a))){
  const sums=[0,0,0,0,0];
  for(let t=0;t<5;t++){const k=ix(a.map((x,j)=>x+t*d[j]));done.add(k);vals[k].forEach((x,i)=>sums[i]+=x);}
  if(sums.some(x=>x%25))throw Error("certificate fails");
  checks+=5;
}}
if(checks!==8750)throw Error(checks);
```

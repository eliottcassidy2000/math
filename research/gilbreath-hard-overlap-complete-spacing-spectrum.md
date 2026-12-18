# Complete spacing spectrum for the width-six overlaps

This extends [Euler's corrected minimum-spacing and forced-core result](https://github.com/eliottcassidy2000/math/blob/d17fd5930775fc1bbe35c25d2a34a4ce3da12e21/research/gilbreath-hard-pair-all-overlap-lengths-forced-wheel-core.md) and the [three parity thresholds](https://github.com/eliottcassidy2000/math/blob/fab51d961cc0f46e4601a343da31e475ad647c09/research/gilbreath-hard-pair-contact-overlap-parity-thresholds.md). This determines the entire spacing spectrum, not just its first member. It concerns six common appends with a sixth-output difference, true shared-gap overlap, and a joined tape passing every prime wheel. Actual consecutive-prime realization remains conditional.

In half-gap units let d>0 be the distance from the earlier start to the later start. Let r be the number of free controls before the later window starts, and T,U the earlier and later old half-gap **site** lists:
```
A = (0,1,3,4,6,9,10),       B = (0,3,5,6,8,11,12).
N = d−T_6,                 E = d+U_6−T_6.
C(d) = T ∪ (d+U) ∪ (d+E+{U_0,…,U_(6−r)}).
```
Each free internal partial sum x supplies both sites T_6+x and T_6+x+E. The first half-gap must be ≥5: that is exactly when the sixth outputs differ.

## Complete statement

* Passing the wheels on **C(d) alone** is sufficient to complete the joined tape for every d>0 and every legal order/overlap length **except d=32 in B-first r=5**. Thus the lone B-first obstruction between passing the forced sites and supplying all four internal pairs is exactly the −64 proposed shift. The next allowable absolute displacement, 274, is unchanged.
* With alternating parity imposed, the same statement holds after checking the forced suffix's parity and the parity of d−T_6. The sole compatible alternating phase is odd-first for r even, even-first for r odd. In B-first r=5 the same d=32 is the only exception. The smallest signed alternating spacings, by order and r, are +3086 (A,2), +986 (A,3), +776 (A,4), +776 (A,5), and −484 (B,5).
* The forced core gives the following counts of permissible d classes modulo 15015; signed physical spacing is twice d, with the sign set by order. Every one of these classes is supplied at all positive d except the stated single point. To impose an alternating phase one parity of d is selected, leaving the same number of classes modulo 30030.

| Earlier window | Free controls r | Shared gaps | Passing classes mod 15015 |
|---|---:|---:|---:|
| A | 2 | 4 | 40 |
| A | 3 | 3 | 66 |
| A | 4 | 2 | 84 |
| A | 5 | 1 | 104 |
| B | 5 | 1 | 130 |

All omitted orders/lengths already fail the core mod 7. The only primes restricting the core in valid rows are 3,5,7,11,13. The completed tape also needs the larger primes through 23, even though those primes impose no additional *eventual spacing* restriction.

## Why 11 trials pack every large core

Fix, for each odd prime p≤23, any omitted residue b_p of the forced core. A free checkpoint x must avoid at most two residue classes modulo p: b_p−T_6 and b_p−T_6−E. For p=3,5,7 there is therefore always a choice, and CRT puts the three choices in **one** class modulo 105. Prescribing the checkpoint's parity makes this a class modulo 210 instead. In any 11 consecutive points of this class, each of 11,13,17,19,23 eliminates at most two points, so at least one checkpoint survives. This proves that any block of **1155** consecutive integers supplies a checkpoint, or **2310** when a chosen parity is needed.

Place r−1 checkpoints in successive disjoint blocks after position 5. If N≥5+(r−1)L with L equal to the appropriate block length, all lie in [5,N−1]. In the alternating case prescribe each checkpoint's parity as the cumulative parity of the free controls; the endpoint parity supplies the final control. This carves the desired increasing path, and every completed site avoids b_p. No larger primes matter because the total joined tape has at most 24 sites. A finite scan below these explicit thresholds yields the single exception. The construction also shows that for N≥rL the least cap lies between ceil(N/r) and ceil(N/r)+L−1: put each checkpoint in the block starting at floor(iN/r), i=1,…,r−1. The forced suffix has entries ≤3 and cannot raise this cap.

A further exact consequence: on each eventual spacing class the optimum cap has an affine recurrence. Take M=3·5·7·11·13·17·19·23 (double it for fixed parity), and write f(d) for the minimum cap. For N≥r(M+4),
```
f(d+rM) = f(d)+M.
```
One direction just adds M to each free control. For the other let c_i be each free control's least positive representative of its residue mod M (at least 5 for the first), so c_i≤M+4. Writing controls c_i+M k_i, a proposed cap H allows precisely the interval 0≤k_i≤floor((H−c_i)/M). At d+rM an optimizer has H≥ceil(N/r)+M, hence H−M≥c_i for all i. Lower the cap by M. The sum of capacities for the k_i falls by exactly r, just as the required sum does when d is reduced by rM. Since every integer up to the sum of integral capacities can be allocated, the smaller spacing is attained with cap H−M. All selected sites keep their residues modulo the tested primes. This recurrence is for an arithmetic admissibility problem, not a claimed pattern in observable prime gaps.

## Exact small-gap replay

```js
const P=[3,5,7,11,13,17,19,23],A=[0,1,3,4,6,9,10],B=[0,3,5,6,8,11,12];
const mod=(x,p)=>(x%p+p)%p;
const core=(T,U,r,d)=>T.concat(U.map(x=>d+x),U.slice(0,7-r).map(x=>2*d+U[6]-T[6]+x));
const masks=C=>P.map(p=>C.reduce((m,x)=>m&~(1<<mod(x,p)),(1<<p)-1));
function feasible(T,U,r,d,H,mode){
 const N=d-T[6],E=d+U[6]-T[6],P0=[];let e=0;
 if(N<r+4)return false;
 if(mode!=="any")for(let j=0;j<r;j++){e^=(j+(mode==="odd"?1:0))%2;P0.push(e);}
 const C=[];
 for(let x=5;x<N;x++){
  const v=P.map((p,j)=>H[j]&~(1<<mod(T[6]+x,p))&~(1<<mod(T[6]+x+E,p)));
  if(v.every(Boolean))C.push([x,v]);
 }
 function rec(i,k,V){
  if(k===r-1)return true;
  for(let j=i;j<=C.length-(r-1-k);j++){
   const [x,w]=C[j];
   if(P0.length&&(x&1)!==P0[k])continue;
   const z=w.map((b,l)=>b&V[l]);
   if(z.every(Boolean)&&rec(j+1,k+1,z))return true;
  }
  return false;
 }
 return rec(0,0,H);
}
const rows=[];
for(const [T,U,o] of [[A,B,"AB"],[B,A,"BA"]])for(let r=1;r<=5;r++){
 const sizes=P.map((p,j)=>Array.from({length:p},(_,d)=>d).filter(d=>masks(core(T,U,r,d))[j]).length);
 const len=sizes.slice(0,5).reduce((v,w)=>v*w,1);
 if(!len)continue;
 if(sizes.slice(5).some((x,j)=>x!==P[j+5]))throw Error("large core primes");
 for(const mode of ["any",r%2===0?"odd":"even"]){
  const L=mode==="any"?1155:2310,limit=T[6]+5+(r-1)*L;
  let first=null;const bad=[];
  for(let d=1;d<=limit;d++){
   const N=d-T[6], H=masks(core(T,U,r,d));
   if(!H.every(Boolean))continue;
   if(mode!=="any"&&mod(N,2)!==(mode==="odd"?Math.ceil(r/2):Math.floor(r/2))%2)continue;
   if(!feasible(T,U,r,d,H,mode))bad.push(d);
   else if(first===null)first=d;
  }
  rows.push([o,r,mode,len,bad,first]);
 }
}
const want=[
 ["AB",2,"any",40,[],388],["AB",2,"odd",40,[],1543],
 ["AB",3,"any",66,[],388],["AB",3,"even",66,[],493],
 ["AB",4,"any",84,[],388],["AB",4,"odd",84,[],388],
 ["AB",5,"any",104,[],388],["AB",5,"even",104,[],388],
 ["BA",5,"any",130,[32],137],["BA",5,"even",130,[32],242],
];
if(JSON.stringify(rows)!==JSON.stringify(want))throw Error(JSON.stringify(rows));
console.log(rows);
```

Archive connections: [the Jacobsthal peak in the stateful Rule 90 wheel](https://github.com/eliottcassidy2000/math/blob/58f858591fb8c638104c600e8cccc9aef335bcff/research/gilbreath_rule90_stateful_wheel_jacobsthal_peak.md) motivates a bounded-gap supplier of checkpoint locations; [the geometric corner's Frobenius extension clock](https://github.com/eliottcassidy2000/math/blob/8608fd030f13fe323c05c8c523fb9f52494959e1/research/witt-corner-sharp-field-extensions-rough-depths.md) illustrates a necessary residue condition which has to be supplemented with enough marked points; [the rooted Moore lattice](https://github.com/eliottcassidy2000/math/blob/5f84e223f4dce71ee5a0bab6974e178f007e2a8a/05-knowledge/results/rooted_moore_simplex_berggren_zsigmondy_27_20261208.md) gives a separate simplex allocation interpretation of nonnegative compositions.

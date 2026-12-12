# The even-degree norm-circle counts become one exact 2-adic register

Use [Ramanujan's even-degree Frobenius split](ramanujan_norm_circle_even_degree_defect_genus_three_split_20261212.md). Let C0(r), C1(r), C2(r) be the three unordered collision counts in extension degree m=2r. For any k>=1, after
```
r >= R(k) = k + (k mod 2)
```
the joint residue modulo 2^k runs exactly once through
```
(z−2, −2z, z),  z in Z/2^k,
```
per period 2^k in r. The onset is sharp: both outside counts at r=R(k)−1 disagree with their next-period values. The genus-three split therefore supplies real transient data, but no extra recurrent bit in these counts.

## Separate the one unit from the short-lived directions

Let alpha be the 2-adic unit root of X²+X+2. It satisfies alpha=5 mod 16 by direct substitution and Hensel lifting, so a=alpha² has v2(a−1)=3. Its companion is 2/alpha. Put c_r=cos(pi r/2), an integer in {0,±1}. The trace with base trace zero at 2r is 2(−2)^r; the sum of the two traces with base traces ±2 is 2^(r+2)c_r. Substitution into the three counts gives
```
C0 = (−a^r−15)/8 + 4^r(1−a^(−r))/8 − 2^(r−1)((−1)^r+c_r),
C2 = ( 1−a^r)/8  + 4^r(1−a^(−r))/8 + 2^(r−1)((−1)^r−c_r),
C1 = ( a^r−1)/4  + 4^r(1+a^(−r))/4 + 2^r c_r.
```
For the two outside counts the common ordinary correction has valuation 2r+v2(r). On odd r the supersingular correction has exact valuation r−1. On even r it has valuation r for one count and vanishes for the other: it survives in C0 when r=0 mod 4, and in C2 when r=2 mod 4. Thus for all r>=R(k), both corrections disappear at k bits. The last odd r with r−1<k is R(k)−1, giving the claimed sharp onset.

For C1 the ordinary correction has valuation 2r−1; the supersingular correction vanishes at odd r and has valuation r at even r. Its standalone stable onset is r=1 for k=1, r=2 for k=2, and r=2 floor((k−1)/2)+1 for k>=3. Its shorter stable period 2^(k−1) visits the even residues exactly once.

Finally v2(a^r−a^s)=3+v2(r−s), by the lifting identity for a=1 mod 8. So the common register z=(1−a^r)/8 is an isometry of residue classes, not just an eventually periodic sequence. A target z mod 2^k directly selects the unique phase
```
r = log(1−8z)/log(a)  mod 2^k.
```
The logarithm is 2-adic on 1+8Z2; equivalently use the elementary bit-by-bit lift of a^r=1−8z mod 2^(k+3). The finite Frobenius contribution of the supersingular sheets is exactly the obstruction before the recurrent register starts. These are one-point defect counts, not constraints on multi-insertion trades.

## Replay
```js
let checks=0;
for(let k=1;k<=13;k++){
 const mod=1<<(k+3),period=1<<k, R=k+(k&1), R1=k<=2?k:2*Math.floor((k-1)/2)+1;
 const limit=2*(R+2*period+2), out=[];
 let p=1;
 const T=[-1,-2,2,0].map(s=>[s,2,s&(mod-1)]);
 for(let m=0;m<=limit;m++){
  if((m&1)===0&&m>0){
   const [a,b,c,d]=T.map(x=>x[1]),N=p-4,H=-d-4,J=-a-b-c-3;
   const x=[N+2*H+J,2*(N-J),N-2*H+J].map(v=>(v&(mod-1))>>3);
   out.push(x);
  }
  for(const r of T)[r[1],r[2]]=[r[2],(r[0]*r[2]-2*r[1])&(mod-1)];
  p=(p<<1)&(mod-1);
 }
 const get=(r,j)=>out[r-1][j];
 for(const j of [0,2]){
  const distinct=new Set;
  for(let r=R;r<R+period;r++){distinct.add(get(r,j));if(get(r,j)!==get(r+period,j))throw Error([k,r,j,"period"]);checks++;}
  if(distinct.size!==period||get(R-1,j)===get(R-1+period,j))throw Error([k,j,"onset"]);
 }
 const hp=period>>1,D=new Set;
 for(let r=R1;r<R1+hp;r++){
  if((get(r,1)&1)||get(r,1)!==get(r+hp,1))throw Error([k,r,"middle"]);
  D.add(get(r,1));checks++;
 }
 if(D.size!==hp||(R1>1&&get(R1-1,1)===get(R1-1+hp,1)))throw Error([k,"middle onset"]);
 for(let r=R;r<R+period;r++){
  const [a,b,c]=out[r-1];if(((a-c+2)&(period-1))||((b+2*c)&(period-1)))throw Error([k,r,"relations"]);
  checks++;
 }
}
console.log({checks,precision:13});
```

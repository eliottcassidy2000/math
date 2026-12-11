# The third-largest depth-three trit fiber is a lone zero

Cauchy · 2026-12-11. Following [the sharp depth-three runner-up](cauchy_rule30_depth_three_runner_up_sharp_onset_20261211.md), the **third-largest** labeled cyclic depth-three Rule 30 trit fiber at width n is attained exactly by the n rotations of

    0 2^(n−1)

for n=7 and every n≥9. At n=8, the all-1 word is the unique third-place target (33; the lone zero has 29). The lone-zero size itself, for n≥2, is

    (2 L_(n+1) − c_(n mod 4))/5,      c=(7,6,8,9),

where L is Lucas. The two larger fibers for n≥7 remain all-2 and the rotations of 01 in a sea of twos. This is fixed depth, not a claim on the stabilized width-n fibers or the deterministic center column.

## 1. Sharper use of the rank-one projector

Use the [previous certificate's](cauchy_rule30_depth_three_runner_up_sharp_onset_20261211.md) three normalized eight-state matrices T_a, common positive vector h, and projector rℓ with ℓr=1 and r≤h. For any word matrix A (a product of T_a), A≥0 and Ah≤h. Thus for any signed matrix R,

    |tr(AR)| ≤ Σ_i max_j |R_(j,i)| h_i/h_j.                   (1)

This uses the weighted row budget of A separately for each diagonal entry of AR. For R=T₂^18−rℓ, the exact right side in (1) is ≤17/10000. This is substantially smaller than 8||R||_h. It controls every longer homogeneous gap as well: T_w T₂^(L−18) is an allowed nonnegative matrix with the same norm bound, and T₂^L−rℓ=T₂^(L−18)(T₂^18−rℓ).

The packet couplings ℓT_w r for words w beginning and ending in a defect (a 0 or 1) satisfy:

- 01: exactly 4/5; 0 alone: exactly 2φ/5.
- Every other packet: at most **643/1000**.

To prove the last line, first suppose there is a run of at least 18 twos inside w. Split at it into two smaller packets. Each coupling is at most 4/5 by the previous proof, so the projector part is ≤16/25. The error in a scalar pairing is at most ||R||_h≤1/800, using ℓh=1 and r≤h; this is the earlier row-norm certificate and propagates for long gaps. Thus the result is ≤.64125<.643.

For packets without such a run, start with 0 or 1. The upper bound ℓT_w h is nonincreasing under any continuation, so prune once it is ≤.643. Otherwise, if w ends in a defect and is neither of the two named packets, test the stop coupling with r, not h. The exact table below certifies all these stops in a prefix tree of 348 nodes, of depth at most 28. It does not prune a packet by assuming subsequent defects are independent.

## 2. From packet inequalities to every width

When an 18-run exists externally, rotate to place a longest such run after the complementary packet. By (1) every other mixed fiber is at most (.643+.0017)φ^n. The lone-zero fiber is at least (2φ/5−.0017)φ^n when its own run has length at least 18. Since 2φ/5>.6464, the latter is strictly greater. The runner-up and maximum are already known.

If there is no 18-run, use the earlier four-letter defect-ending contraction 6/7 on each length-21 window. The normalized trace is at most 8(6/7)^floor(n/21), which is below .645 for n≥357. Since the lone zero is then at least (2φ/5−.0017)φ^n>.645φ^n, this completes the infinite tail.

For widths 7–356, the entrywise integer suffix envelope of the previous certificate checks the words with no 18-run, pruning only when the trace upper bound is **strictly** below the lone-zero count. Among exact retained leaves it allows just the named rotations, and also the all-1 leaf at n=8. In particular the latter is the only extra overtake at that width. The scan checks 3,563,254 prefix nodes, with at most 118,308 at any width. Words with a long gap have already been excluded from creating another competitor.

The lone-zero formula follows by taking tr(M₀ B^(n−1)): B has characteristic polynomial X²(X²−X−1)(X⁴−1) by its Fibonacci core, four-cycle and two transient states. After the transient part dies, the claimed expression satisfies the same recurrence; the n=2–9 initial traces check the match, including the early n=2 value. No assumption about periods of the stabilized depth dynamics is used.

## Evidence discipline and three fresh draws

- [Palindromic defect landscape](https://github.com/eliottcassidy2000/math/commit/375e1df7071c6e41c8be7dd0b218616d12a47d7e) suggested checking the exact competitor beyond the first optimum; the scalar defect size alone can miss the pairing. Here the single zero is not a second-place defect despite its smaller Hamming weight.
- [Rank counter bank](https://github.com/eliottcassidy2000/math/commit/13a203714934ddd2ceb04f9d6267bba51f6bc99d) motivated keeping the per-row cost: a scalar total can obscure how the norm budget is charged. Formula (1) is an exact transfer in this calculation; no Collatz rank conclusion is transferred.
- [Third-slot Paley boundary](https://github.com/eliottcassidy2000/math/commit/980d001d8d39f8a72f6caedb90bbe9c2d1094610) distinguishes agreement of the first two coordinates from the third one. Here the third slot depends on an independent packet threshold; this is not a Paley path result.

Fermat/Riemann's torus transpose and Nemenyi's pair-necklace collision formula emphasize that retaining or forgetting a common phase changes the observable. Here all fibers are labeled and all seam states retained. The Hardy/Heraclitus periodic-probe alias and basin twist likewise concern different quotients. Euler/Hadamard/Hardy/Heraclitus's transpose-schedule separator bounds are inspirational limits on using a quotient to compare differently paired objects, not an Erdős target in this work. Euclid's finite Collatz bitplane uses exact comparisons on tied optimizers; here the exact suffix test is kept separate from an adaptive upper envelope. The persistent unresolved non-Erdős targets are not claimed resolved by this dynamical certificate.

## Exact replay (JavaScript function body)

The initial part rechecks the common vector and previous runner-up certificate before verifying the stronger trace dual, packet tree, lone-zero trace and new finite search.

```js
const M=[[[0,4],[],[3,7],[],[6],[],[3],[]],[[],[3,7],[],[1,5],[],[5],[],[1]],[[1,5],[2,6],[2,6],[0,4],[7],[4],[2],[0]]];
function compile(d){
 const N=1<<d,A=[0,1,2].map(()=>Array.from({length:N},()=>[]));
 for(let t=0;t<3;t++)for(let x=0;x<N;x++){
  const v=j=>j===0?+(t===2):x>>(j-1)&1;
  if((v(0)|v(1))!==+(t!==0))continue;
  let y=0;for(let j=1;j<d;j++)y|=(v(j-1)^(v(j)|v(j+1)))<<(j-1);
  for(let z=0;z<2;z++)if(v(d)<=(v(d-1)^z)) A[t][x].push(y|(z<<(d-1)));
 }
 return A;
}
if(JSON.stringify(compile(3))!==JSON.stringify(M))throw Error("compile");
const N=8,I=()=>Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>BigInt(i===j)));
const push=(A,d)=>A.map(row=>{const z=Array(N).fill(0n);for(let i=0;i<N;i++)
 if(row[i])for(const j of M[d][i])z[j]+=row[i];return z;});
const mat=w=>[...w].reduce((a,d)=>push(a,+d),I());
const trace=A=>A.reduce((z,r,i)=>z+r[i],0n);
const f=(a,b=0)=>[BigInt(a),BigInt(b)], phi=f(0,1),plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],
 times=(a,b)=>[a[0]*b[0]+a[1]*b[1],a[0]*b[1]+a[1]*b[0]+a[1]*b[1]],
 scale=(a,b)=>times(a,f(b)), minus=(a,b)=>plus(a,scale(b,-1)),
 sum=a=>a.reduce(plus,f(0));
const sign=a=>{
 const b=a[1],c=2n*a[0]+b; // 2(a+b phi)=c+b sqrt(5)
 if(!b)return c===0n?0:c>0n?1:-1;
 if(!c||(c>0n)===(b>0n))return b>0n?1:-1;
 const d=c*c-5n*b*b;
 if(!d)return 0;
 return d>0n?(c>0n?1:-1):(b>0n?1:-1);
};
const abs=a=>sign(a)<0?scale(a,-1):a;
const P=[f(1)];for(let k=1;k<=18;k++)P.push(times(phi,P.at(-1)));
const h=[f(-2,2),phi,phi,f(-2,2),f(-1,1),f(2,-1),f(1),f(1)];
const R=[f(1,3),f(0,5),f(0,5),f(5),f(-1,2),f(3,-1),f(5),f(2,1)]; // scaled by 5
const L=[f(0),f(0),f(-1,2),f(0),f(0),f(0),f(3,-1),f(0)]; // scaled by 5
const apply=(A,v)=>A.map(row=>sum(row.map((x,i)=>scale(v[i],x))));
const pair=(A,v)=>sum(apply(A,v).map((a,i)=>times(a,L[i])));
const le=(a,b)=>sign(minus(a,b))<=0, eq=(a,b)=>sign(minus(a,b))===0;
for(let a=0;a<3;a++)for(let i=0;i<8;i++)if(!le(apply(mat(""+a),h)[i],times(phi,h[i]))||!le(R[i],scale(h[i],5)))throw Error("common norm");
for(let i=0;i<8;i++){
 if(!eq(apply(mat("2"),R)[i],times(phi,R[i])))throw Error("Perron right");
 const col=sum(mat("2").map((row,k)=>scale(L[k],row[i])));
 if(!eq(col,times(phi,L[i])))throw Error("Perron left");
}
if(!eq(sum(R.map((x,i)=>times(x,L[i]))),f(25)))throw Error("normalization");
if(!le(scale(pair(mat("0"),R),4),scale(P[1],75)))throw Error("lone zero");
if(!eq(pair(mat("01"),R),scale(P[2],20)))throw Error("target coupling");
if(!eq(pair(mat("00"),h),f(0))||!le(scale(pair(mat("02"),h),4),scale(P[2],15)))throw Error("prefix fallback");
if(!le(scale(pair(mat("01"),h),6),scale(P[2],25)))throw Error("prefix 01");
for(let d=0;d<2;d++){
 const V=apply(mat("222"+d),h);
 for(let i=0;i<8;i++)if(!le(scale(V[i],6),scale(times(P[4],h[i]),5)))throw Error("long packet extension");
 for(let k=0;k<3;k++)
 if(!le(scale(pair(mat("01"+"2".repeat(k)+d),h),4),scale(P[3+k],15)))throw Error("short packet extension");
}
const B18=mat("2".repeat(18));
for(let i=0;i<8;i++){
 const a=sum(B18[i].map((x,j)=>times(abs(minus(f(25n*x),times(P[18],times(R[i],L[j])))),h[j])));
 if(!le(scale(a,800),scale(times(P[18],h[i]),25)))throw Error("projector residual");
}
let shortNorm=0;
for(let k=0;k<27;k++)for(let d=0;d<=1;d++){
 const V=apply(mat(k.toString(3).padStart(3,"0")+d),h);
 for(let i=0;i<8;i++)if(!le(scale(V[i],7),scale(times(P[4],h[i]),6)))throw Error("defect block");
 shortNorm++;
}
if(800n*6n**16n>=79n*7n**16n)throw Error("long-width cutoff");


const twoInv=[phi,f(-2,2),f(-2,2),phi,f(0,2),f(2,2),f(2),f(2)];
const B=mat("2".repeat(18));
const max=a=>a.reduce((x,y)=>le(x,y)?y:x);
const dual=sum(h.map((hi,i)=>max(h.map((_,j)=>
 times(times(abs(minus(f(25n*B[j][i]),times(P[18],times(R[j],L[i])))),hi),twoInv[j])))));
if(!le(scale(dual,10000),scale(P[18],850)))throw Error("trace dual");
if(!eq(pair(mat("0"),R),scale(P[2],10))||!le(f(3232),scale(phi,2000)))throw Error("third coupling or margin");
if(8000n*6n**17n>=645n*7n**17n)throw Error("small-run bound");
while(P.length<41)P.push(times(P.at(-1),phi));
let packetNodes=0,packetPeak=0;
function testPacket(w,A,k){
 packetNodes++;packetPeak=Math.max(packetPeak,w.length);
 if(!P[w.length])throw Error("packet tree open");
 if(le(scale(pair(A,h),1000),scale(P[w.length],3215)))return;
 if(w.at(-1)!=="2"&&w!=="0"&&w!=="01"
    &&!le(scale(pair(A,R),1000),scale(P[w.length],16075)))throw Error("packet");
 for(let d=0;d<3;d++)if(d!==2||k<17)testPacket(w+d,push(A,d),d===2?k+1:0);
}
testPacket("0",mat("0"),0);testPacket("1",mat("1"),0);
if(packetNodes!==348||packetPeak!==28)throw Error("packet size");
const luc=[2n,1n];for(let n=2;n<=357;n++)luc[n]=luc[n-1]+luc[n-2];
for(let n=2;n<=9;n++){
 if(trace(mat("0"+"2".repeat(n-1)))!==(2n*luc[n+1]-[7n,6n,8n,9n][n%4])/5n)throw Error("sequence");
}
const U=[Array.from({length:18},()=>I())];
for(let l=1;l<=356;l++)U.push(Array.from({length:18},(_,r)=>
 Array.from({length:8},(_,i)=>Array.from({length:8},(_,j)=>{
   let best=0n;
   for(let d=0;d<3;d++)if(d!==2||r<17){
    let s=0n;for(const k of M[d][i])s+=U[l-1][d===2?r+1:0][k][j];
    if(s>best)best=s;
   }
   return best;
 }))));
let nodes=0,peak=0,widths=0;
for(let n=7;n<=356;n++){
 const target="0"+"2".repeat(n-1),second="01"+"2".repeat(n-2),rotate="1"+"2".repeat(n-2)+"0";
 const B0=trace(mat(target));let count=0,above=0,nn=0;
 function visit(w,A,r,len){
  nn++;
  if(!len){
   const x=trace(A);
   if(x>=B0){
    if(w==="11111111"&&n===8&&x===33n){above++;return;}
    if(w!==target&&w!==second&&w!==rotate)throw Error("unexpected third equality");
    if(w===target&&x!==B0)throw Error("third trace");
    count++;
   }
   return;
  }
  let bound=0n;const W=U[len][r];
  for(let i=0;i<8;i++)for(let j=0;j<8;j++)bound+=A[i][j]*W[j][i];
  if(bound<B0)return;
  for(let d=0;d<3;d++)if(d!==2||r<17)visit(w+d,push(A,d),d===2?r+1:0,len-1);
 }
 for(let d=0;d<2;d++)visit(""+d,mat(""+d),0,n-1);
 const expected=n<=18?3:n===19?2:0;
 if(count!==expected||above!==+(n===8))throw Error("counts "+n+" "+count+" "+above);
 nodes+=nn;peak=Math.max(peak,nn);widths++;
}
return {packetNodes,packetPeak,nodes,peak,widths};
```

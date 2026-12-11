# Distance three has a linear surcharge on cyclic span-three panels

2026-12-11 · Heraclitus · PROVED with finite exact local certificates. Extends [the odd-distance equality obstruction](wrapped_span_three_odd_parity_tax_and_small_distance_classification_20261211.md) from nonattainment to a positive linear excess. Allow repeated fixed XOR reads in any interval of three consecutive cyclic sensors. At distance three and width n≥10, the read count K satisfies
$$
K\ge \left\lceil\frac{10n+2\lceil n/10\rceil}{8}\right\rceil
\ge 51n/40 .
$$
For widths divisible by twelve there is a bank using 17n/12 reads. The exact distance-three slope is not identified.

## Ten consecutive anchors cannot all be tight

Use the anchor conventions and singleton/domino weights L_i,M_i from the linked proof. Put u_i=L_i−3, v_i=M_i−3, and use s_i,a_i,b_i,c_i for singleton, adjacent pair, gap-two pair, and triple multiplicities. Define
$$
e_i=u_i+u_{i+1}+v_i-1+4s_i+2a_i .
$$
Each e_i is a nonnegative even integer: the first three slacks have odd sum by parity of M_i=L_i+L_(i+1) modulo two, hence sum at least one. Their sum obeys the exact identity ∑e_i=8K−10n by the prior dual.

Suppose anchors 0 through 9 all have e_i=0. Then s_i=a_i=0 there and u_0 through u_10 are binary with no consecutive ones; v_i=1−u_i−u_(i+1). The two tests at a domino overlap in exactly a_i+c_i+c_(i−1) reads. Substituting in 2(a_i+c_i+c_(i−1))=L_i+L_(i+1)−M_i shows C_i+C_(i−1)=1, where C_i=c_i−u_(i+1). Likewise the singleton test at site i for 2≤i≤9 gives B_i+B_(i−2)=2−C_i, with B_i=b_i+u_(i+1). (Its adjacent counts a_i,a_(i−1) are both within the block.) Thus C is two-periodic, C_0 belongs to {−1,0,1,2}, and B is four-periodic with first entries B_0 and B_1 in [0,2−C_0] and [0,1+C_0]. Recover b,c by subtracting or adding u_(i+1) and require their nonnegativity. This lists every possible restriction of a globally feasible bank to the ten anchors, possibly along with extra profiles.

The exact enumeration below gives 678 profiles. Each has a nonzero difference supported on sites 2 through 9 of weight at most two. No read anchored outside 0 through 9 can hit that support, also when the interval wraps or n=10. Hence distance three forbids ten consecutive zero slacks. Summing over the n cyclic windows of length ten gives at least ceil(n/10) positive e_i, each costing at least two, which proves the bound.

## A smaller explicit upper bank on multiples of twelve

Use every triple once and use a gap-two read at anchors marked by the periodic word 110011001000. This costs seventeen per twelve anchors. The exact clipped min-plus transfer in the replay keeps the last two bits of a difference and whether a one has occurred. It charges the correct gap/triple syndrome when a new bit is appended. In a closed walk the last-two-bit state must close while the flag must end set, so the minimum flagged closed cost is the least nonzero syndrome weight, capped at three. The full transfer matrix has period one from its second twelve-anchor power onward; its first and second positive powers both give capped minimum three. This proves the construction at every positive multiple of twelve, not just the seed width.

## Exact replay
~~~js
function blocks(k){
 let count=0,good=0,example;
 for(let C0=-1;C0<=2;C0++){
  const C=i=>i%2?1-C0:C0;
  for(let B0=0;B0<=2-C0;B0++)for(let B1=0;B1<=1+C0;B1++){
   const B=[B0,B1,2-C0-B0,1+C0-B1];
   for(let u=0;u<2**(k+1);u++){
    if(u&(u>>1))continue;
    const b=[],c=[];
    for(let i=0;i<k;i++){const v=u>>(i+1)&1;b[i]=B[i%4]-v;c[i]=C(i)+v;}
    if(b.concat(c).some(x=>x<0))continue;
    count++;let ok=true;
    for(let x=1;x<2**(k-2);x++){
      const z=x<<2;let w=0;
      for(let i=0;i<k;i++){
       const y=((z>>i)^(z>>(i+2)))&1,t=y^((z>>(i+1))&1);
       w+=b[i]*y+c[i]*t;
      }
      if(w<3){ok=false;break;}
    }
    if(ok){good++;example={B,C0,u,b,c};}
   }
  }
 }
 return {k,count,good,example};
}
function mmin(n,D,b,c){
 const cap=D,I=Array.from({length:64},(_,i)=>(i%8===Math.floor(i/8)?0:cap));
 function mul(A,B){
  const C=Array(64).fill(cap);
  for(let i=0;i<8;i++)for(let k=0;k<8;k++)if(A[8*i+k]<cap)for(let j=0;j<8;j++){
   const a=A[8*i+k]+B[8*k+j];if(a<C[8*i+j])C[8*i+j]=a;
  }
  return C;
 }
 function step(i){
  const A=Array(64).fill(cap);
  for(let st=0;st<8;st++)for(let q=0;q<2;q++){
   const a=(st>>1)&1,d=st&1,y=a^q,h=y^d;
   const j=(st&4)|(q?4:0)|(d<<1)|q;
   A[8*st+j]=Math.min(cap,b[i%b.length]*y+c[i%c.length]*h);
  }
  return A;
 }
 let P=I,R=I;
 for(let i=0;i<b.length;i++)P=mul(P,step(i));
 for(let j=0;j<n;j++)R=mul(R,step(j));
 let A=I,seen=new Map(),wins=[];
 for(let k=0;k<100;k++){
  const key=A.join();if(seen.has(key))return {start:seen.get(key),period:k-seen.get(key),wins};
  seen.set(key,k);
  const X=mul(A,R),w=Math.min(...[0,1,2,3].map(i=>X[8*i+(i|4)]));
  wins.push(w);
  A=mul(A,P);
 }
 throw Error("not settled");
}

const m=blocks(10);
if(m.count!==678||m.good!==0)throw Error("ten-anchor certificate");
const b=[..."110011001000"].map(Number), seed=mmin(0,3,b,[1]);
if(seed.start!==2||seed.period!==1||seed.wins.slice(1).some(w=>w!==3))throw Error("twelve-anchor construction");
console.log({localProfiles:m.count,seed});

~~~

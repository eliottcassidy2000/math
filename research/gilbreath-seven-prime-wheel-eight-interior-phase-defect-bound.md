# Eight interior ramp phases amplify the seven-prime defect bound

Let q be the sharp-tent parameter and s its scale, coprime to 15. Suppose all but K labels are primes above 29. At least six of {7,11,13,17,19,23,29} divide s whenever
```
K < 32 floor(q/10005) + 2 #{e in E : e < q mod 10005},
E = {349,1249,1588,2500,2921,3750,4116,5001,5379,6252,6655,7502,7836,8753,9222,10003}.
```
At q=100,000 this handles **317** misses, versus 37 in the earlier [bare-block bound](https://github.com/eliottcassidy2000/math/blob/f82b368e06c46a30ee5a75ec771dc402806bb3ef/research/gilbreath_seven_prime_wheel_linear_defect_budget_20261215.md). This uses sixteen disjoint windows in each complete wheel period per ramp. It is a sufficient wheel bound, not a claim about the true defect density. For low width it can be combined by maximum, not by addition, with the [eight-miss tied-end certificate](https://github.com/eliottcassidy2000/each-problem/blob/991f9ff51805250451c8968f6c1eec526a27c6da/gilbreath/seven-prime-wheel-disjoint-end-eight-defect-certificate.md).

## Certifying the additional phases

Fix a pair a,b of omitted primes and P=15ab. Normalize both labels and half-gaps by s modulo P. This is legal because s is a unit on this wheel. Write v_h for the current half-gap and t_h for the label after it. From an arbitrary starting gap and any unit starting label at time h, the zero-defect frontier uses moves ±(h+1), ±(h+2), … and label updates t'=t+2v'. The bitset recurrence in the replay certifies extinction after L_i moves at every phase h_i=floor(iP/8) for i=0,…,7. Thus the inclusive window [h_i,h_i+L_i] must contain a nonunit. Nothing about the initial tie is assumed at these interior phases.

For the reflected witness put H=P−h_i−1. The backwards state after s reverse steps is
```
(v_(H−s), −t_(H−s−1)).
```
The signed changes have magnitudes h_i+s modulo P, up to sign, and the label update is still twice the new gap. Therefore the same extinction test proves a nonunit in [P−h_i−L_i−2, P−h_i−2]. The −2 is significant: the reverse state reads the label on the other side of its current gap. The sixteen windows for each pair are pairwise disjoint and stay inside one period; both facts are verified by integer inequalities below. Period shifts preserve the recurrence.

The physical label indexing is that of the original bare-block bound. Keep time labels 0,…,q−1 on each ramp, which occupy disjoint physical sites. If q=kP+r, these windows force at least 2[16k+#windows ending before r] physical defects. The largest period is 10005 (pair 23,29), and after sorting by endpoint all other 15ab endpoint lists are componentwise no later. If their complete-period count exceeds the largest-period count their bound is already stronger; if equal, their remainder is at least as large. This gives the common formula. Since each omitted pair would contradict K below this number, at most one of the seven primes may be omitted. Different wheels are **not** charged independently.

## Exact replay

```js
function bare(ps,cap,start=0){
 const P=ps.reduce((a,b)=>a*b,1),N=BigInt(P),one=1n,mask=(one<<N)-one;
 let U=0n;for(let t=P-1;t>=0;t--)U=(U<<one)|BigInt(+ps.every(p=>t%p));
 const sh=Array.from({length:P},(_,v)=>BigInt(2*v%P)),rest=sh.map(x=>N-x);
 let A=Array(P).fill(U),G=Array(P).fill(0n);
 for(let q=1;q<=cap;q++){
  let alive=false,h=(q+start)%P;
  for(let v=0;v<P;v++){
   let a=v+h,b=v-h;if(a>=P)a-=P;if(b<0)b+=P;
   const z=A[a]|A[b],w=(((z<<sh[v])|(z>>rest[v]))&mask)&U;
   G[v]=w;if(w)alive=true;
  }
  if(!alive)return q;[A,G]=[G,A];
 }
 return null;
}

const rows=[[7,11,37,48,46,38,35,48,50,37],[7,13,37,37,61,48,35,38,61,48],[7,17,37,38,61,48,35,37,61,48],[7,19,37,48,61,38,35,48,61,37],[7,23,37,48,61,37,35,48,61,38],[7,29,37,37,61,48,35,38,61,48],[11,13,82,62,70,60,82,70,54,70],[11,17,86,77,90,72,83,62,54,60],[11,19,97,72,54,77,83,60,90,62],[11,23,97,60,54,62,83,72,90,77],[11,29,97,62,90,60,83,77,54,72],[13,17,90,151,112,117,102,78,112,88],[13,19,127,126,112,151,102,88,138,78],[13,23,144,88,112,78,102,126,138,162],[13,29,144,78,138,88,102,162,112,126],[17,19,184,173,179,144,226,204,144,163],[17,23,178,191,212,217,237,242,226,153],[17,29,202,303,282,279,300,213,224,304],[19,23,232,259,247,264,229,249,265,242],[19,29,288,280,338,306,317,295,318,280],[23,29,349,338,420,365,377,402,333,468]];
let ends=[];
for(const [a,b,...L] of rows){
 const P=15*a*b,W=[];
 for(let i=0;i<8;i++){
  const h=Math.floor(i*P/8), l=L[i];
  if(bare([3,5,a,b],l,h)!==l)throw Error("wrong extinction "+[a,b,h,l]);
  W.push([h,h+l],[P-h-l-2,P-h-2]);
 }
 W.sort((u,v)=>u[0]-v[0]);
 if(W.some(([l,r],i)=>l<0||r>=P||i>0&&l<=W[i-1][1]))throw Error("window overlap");
 ends.push(W.map(x=>x[1]));
}
const E=ends.at(-1);
if(String(E)!=="349,1249,1588,2500,2921,3750,4116,5001,5379,6252,6655,7502,7836,8753,9222,10003"||
   ends.some(row=>row.some((v,i)=>v>E[i])))throw Error("common clock");
if(32*Math.floor(100000/10005)+2*E.filter(x=>x<100000%10005).length!==318)throw Error("example");
```

Three archive routes: [central Pascal defects](https://github.com/eliottcassidy2000/abstract-structures/commit/e3dc8f0cd7bcb658b8d9898747f2333b6f0f113f) show why a boundary shift must stay marked; [prime-scale power survivals](https://github.com/eliottcassidy2000/math/blob/fa6ecfef3cecdfd1ab3530b736f06bca08ddc7e0/research/gilbreath-sharp-tent-first-three-wheel-survival-for-scales-three-and-five.md) illustrate frontiers that do not go extinct under different scale hypotheses; and [the joint CRT tails atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/disjoint-prime-packets-conditional-crt-tail-density.md) is a related distinction between local conditions and physically disjoint supports. None of these calculations proves that an admissible tent occurs among consecutive primes.

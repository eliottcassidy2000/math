# Every fourteen-owner quarter-phase bank reaches phase 7544

On either original quarter-phase Collatz rail at T≥1, a fixed bank of fourteen distinct products that corrects one incorrect product report has a crossing phase at least **7544**, even when price-four products and all off-center offsets are allowed. In particular, at T=1 its square side is at least **12,300,321 on plus and 12,298,584 on minus**. This is a global lower bound on the named boards, not a matching radius. Allowing repeated virtual reports at a phase is harmless for this lower bound.

## Force the entire low-cap price envelope

Use the [physical quota weights](https://github.com/eliottcassidy2000/math/blob/ee80271fd780b89f1e8ca40100c80c09b9003b7d/research/collatz-quarter-phase-forced-product-strip-quota.md), namely (1,2,1,1,2,1,1,2,2,1) on the ten within-scale pairs. Each has at least three disagreements. For phase at most 7543, the sole price-four phase is 5546, hitting scales 4 and 8. Every product that hits scale 0 has price at most two. Let E count the high-price products and d_i the within-scale distances. Comparing the charge 42 with the baseline of three per slot gives
```
 E = Σ w_i(d_i−3) + Σ_(slots with price <3)(3−price).
```
Since d₈≥E, and the three scale-0 hits each cost at least one on the right, E≥3 and E≥2(E−3)+3. Consequently E=3 and every d_i=3. All three high rows are the same exact quotient signature at phase 5546. All three low rows hit scale 0 and cost exactly one; the other eight are price three. No other hit can touch scales 4 or 8.

Every remaining eligible phase therefore uses its full divisibility mask; neither a proper subset nor a no-flip baseline can qualify. Phase 5546 itself has no useful proper subset after scales 4 and 8 are filled. The replay consumes all remaining degree demand across the eligible phases, allowing arbitrary repetitions and not requiring factorability. Of the 798 multisets, 436 give minimum distance zero, 350 give one, and 12 give two. **None can correct one wrong report.**

For T≥1 the original N is already large enough that these quotient windows are separated. A product in the original square can only meet a threshold k m_i or k(m_i+12) with k≤145; threshold offsets from yN/4 are bounded by 145·48/4. Distinct integer phases are therefore separated, with no interactions between their transition windows. At y=7544 the earliest within-scale flip starts at P=1886N−92 on plus or 1886N−460 on minus. Any larger phase starts at a larger product, since the phase spacing N/4 dominates the bounded offsets. Taking square roots at T=1 gives the stated integer side lower bounds. This lower bound leaves space between the cutoff and the [smaller exact three-replacement crops](https://github.com/eliottcassidy2000/math/blob/bdebedeac63f20dab3299a3bef3f81cf2aa87513/research/collatz-quarter-phase-fourteen-exact-three-product-replacement.md); it is not a Collatz convergence result.

```js
const a=[164,184,84,124,94,144,104,129,59,64],w=[1,2,1,1,2,1,1,2,2,1];
const row=y=>a.reduce((s,v,i)=>{const b=Math.floor(y/v)&1;return s|(b<<i)|((b^Number(y%v===0))<<(i+10));},0);
const X=[];let high=[];
for(let y=1;y<=7543;y++){
 const I=a.flatMap((v,i)=>y%v?[]:[i]),p=I.reduce((s,i)=>s+w[i],0);
 if(p>3)high.push(y);
 if(I.includes(0)&&p>2)throw Error("cheap zero required");
 if(I.some(i=>i===4||i===8))continue;
 if(p===3||(p===2&&I.includes(0)))X.push({y,I});
}
if(high.join()!=="5546")throw Error("high prices");
const Y=a.map((_,i)=>X.flatMap((r,j)=>r.I.includes(i)?[j]:[])),N=a.map((_,i)=>[4,8].includes(i)?0:3);
const F=row(5546),use=[],hist=[0,0,0,0],pairs=[];
for(let i=0;i<20;i++)for(let j=i+1;j<20;j++)pairs.push([i,j]);
function go(B){
 if(N.every(n=>!n)){
  if(use.length!==11)throw Error("row count");
  const W=[F,F,F,...use.map(j=>row(X[j].y))];
  let d=14;
  for(const [i,j] of pairs)d=Math.min(d,W.reduce((s,x)=>s+((x>>i^x>>j)&1),0));
  hist[d]++;return;
 }
 let v=-1,J,b=Infinity;
 for(let i=0;i<10;i++)if(N[i]){
  const Q=Y[i].filter(j=>!(B>>BigInt(j)&1n)&&X[j].I.every(k=>N[k]>0));
  const m=Q.length**N[i];if(!m)return;if(m<b){b=m;v=i;J=Q;}
 }
 const C=Y[v].reduce((s,j)=>s|1n<<BigInt(j),B);
 function take(i,k){
  if(!k){go(C);return;}
  for(;i<J.length;i++){const j=J[i],I=X[j].I;if(!I.every(k=>N[k]>0))continue;
   I.forEach(k=>N[k]--);use.push(j);take(i,k-1);use.pop();I.forEach(k=>N[k]++);}
 }
 take(0,N[v]);
}
go(0n);
if(hist.join()!=="436,350,12,0")throw Error(hist);
for(const [j,lo,R] of [[4915n,92n,12300321n],[1229n,460n,12298584n]]){
 const N=(6144n*2124n+j)*6145n, P=1886n*N-lo;
 if(R*R<P||(R-1n)**2n>=P)throw Error("radius");
}
```

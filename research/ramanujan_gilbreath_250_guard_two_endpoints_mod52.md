# The 250-gap return needs no folded-height reads on a mod-52 chart

The size-250 donor ends at 387096383; the earlier old-cap offender ends at 387100793, at offset +224 from that anchor. Retain the **two outer labels** 387095867 and 387101107 for the 255 consecutive-prime slots at offsets −14…+240, their ordered residues mod 52, strict increase, and exclusion of multiples of 3 or 5. The actual two endpoints of the size-250 gap are not fixed.

| Marked gap | Number of lifts | Row at depth 228, ends +214…+240 |
|---:|---:|:---|
| 42 | 504 | cap two |
| 94 | 216 | same cap-two row |
| 198 | 48 | same cap-two row |
| 250 | 24 | actual row |

Only eight of the 27 heights differ, at offsets +216…+219 and +224…+227. In those positions the actual values are (6,6,6,6,12,12,10,8), and the alternate values are (2,2,2,2,0,0,2,0). Both rows satisfy every cap-four comparison that the actual row satisfies in the contained cone, because the alternate is already cap two. The two families thus have the same *joint* hot mask as the reference alone. The last hot entry is 6 at (+224,234) and the depth-235 strip has cap four. Every reference return profile at depths 229/230 is therefore still safe wherever its comparisons are inside this strip; the raw certificate does not assert a new cap outside it or reconfirm the 100,000-prime scan. A single raw bit (gap >198) selects the exact folded row, but the guard does not need it.

The same transfer also holds for mod 56 (1,344 lifts: 96 actual, 1,248 cold) and mod 64 (416: 32 actual, 384 cold). Dependence on the modulus is real: mod 58 with the same other inputs has 1,120 lifts and admits depth-235 entries as high as 26. For a one-slot witness that mod 52 does not reconstruct the row, replace 387096383 by 387096331, leaving every other label fixed.

The lift enumerator starts at the first known label and uses the least positive prescribed gap residues, giving a base vector r. Then x_i=r_i+M k_i with nondecreasing integral k_i. The fixed last label sets its final value; a backward Boolean suffix table enforces the wheel before enumeration. No folded checks go into admission.

```js
const ok=(b,why)=>{if(!b)throw Error(why);};
const P=387096383,pr=[];
for(let x=P-4000;x<P+8000;x+=2){
 let prime=true;for(let j=3;j*j<=x;j+=2)if(x%j===0){prime=false;break;}
 if(prime)pr.push(x);
}
const h=pr.indexOf(P),A=pr.slice(h-14,h+241);
ok(A.length===255&&A[0]===387095867&&A.at(-1)===387101107&&A[238]===387100793,"source");
const step=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
const fold=(x,d)=>{while(d--)x=step(x);return x;};
function enumerate(T,M,visit){
 const n=T.length-1,r=[T[0]];
 for(let i=1;i<=n;i++)r.push(r[i-1]+1+(T[i]-T[i-1]-1)%M);
 const K=(T[n]-r[n])/M,s=Array.from({length:n+1},()=>new Uint8Array(K+1));
 s[n][K]=1;
 for(let i=n-1;i>=0;i--){let suffix=0;for(let k=K;k>=0;k--){
  suffix|=s[i+1][k];const x=r[i]+M*k;s[i][k]=suffix&&x%3!==0&&x%5!==0;
 }}
 const x=[T[0]];
 function walk(i,k){
  if(i>n){visit(x);return;}
  for(let v=k;v<=K;v++)if(s[i][v]){x[i]=r[i]+M*v;walk(i+1,v);}
 }
 walk(1,0);
}
const R=fold(A,228),C=[...R];
for(const j of [216,217,218,219,224,225,226,227])C[j-214]=j<224||j===226?2:0;
ok(Math.max(...C)===2&&fold(R,6)[224-220]===6&&Math.max(...fold(R,7))===4,"return");
for(const [M,expected,exact] of [[52,792,24],[56,1344,96],[64,416,32]]){
 let n=0,hot=0;const gaps={};
 enumerate(A,M,T=>{
  n++;const g=T[14]-T[13];gaps[g]=(gaps[g]??0)+1;hot+=+(g===250);
  ok(fold(T,228).join()===(g===250?R:C).join(),"fiber "+M);
 });
 ok(n===expected&&hot===exact,"count");
 if(M===52)ok(JSON.stringify(gaps)==='{"42":504,"94":216,"198":48,"250":24}',"gap counts");
}
const witness=A.slice();witness[14]-=52;
ok(fold(witness,228).join()===C.join(),"one-slot witness");
let n58=0,max58=0;enumerate(A,58,T=>{n58++;max58=Math.max(max58,...fold(T,235));});
ok(n58===1120&&max58===26,"nonmonotone modulus");
```

See [250-gap frontier and minimum profile census](https://github.com/eliottcassidy2000/math/commit/9384a29b1197bcf427e8eebbafcd1ccb4e23cde3), [the first-breaker prime scan](https://github.com/eliottcassidy2000/math/commit/2c77772c5328742000581afeee8da3bc36cf1c71), and [the 282-gap outer-endpoint chart](https://github.com/eliottcassidy2000/math/commit/9cf097b58dd6950a391ea19310e0d682e0ab29fd).
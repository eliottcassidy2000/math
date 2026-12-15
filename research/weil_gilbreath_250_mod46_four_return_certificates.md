# A mod-46 raw chart certifies the 250-gap returns

Use prime source offsets −12…+240 about (P_0=387096383), the right endpoint of the 250 gap. The two exact outer labels are 387095897 and 387101107. Fix the ordered residue word modulo 46, preserve strict increase, and exclude multiples of 3, 5, 7 and 11. Add just:
1. at the raw slot +165, exclude a multiple of 17;
2. on the first three raw gaps (u,v,w) of the strip, require `|u-v| < |v-w|`.

There are **120 ordered integer lifts**, and every one is bounded by the actual columnwise hot-depth word for each of four returns: cap four from base 229 or 230, and caps six and eight from base 229. The actual tape is among the lifts, so the common hot-depth envelopes equal the reference ones, not merely an upper bound wider than them. The corresponding minimum positive-cell costs and profile counts are **(12,81), (11,91), (7,2), (4,1)**. This is a different tradeoff from the [mod-52 certificate without extra observations](https://github.com/eliottcassidy2000/math/blob/566e959c8e6ab2ced34fdf3f9017dd6b8077deab/research/ramanujan_gilbreath_250_guard_two_endpoints_mod52.md) and the [mod-56 and mod-84 certificates](https://github.com/eliottcassidy2000/math/blob/96f08a11bdd493b1a36b4f8fb475b2dccec5b90a/research/gilbreath_250_gap_two_anchor_two_returns_20261215.md). The other lifts are not claimed to be consecutive primes.

## Why the shallow comparison matters

Even the **full wheel through 19**, the exact marked 250 gap, and the entire first layer of raw comparison signs do not force the stated cap-four profile in this mod-46 chart. Shift only label −11 by +46, from 387095953 to 387095999. This changes the first three gaps from (56,54,4) to (102,8,4), which keep the same first comparisons. All other raw comparisons also agree. The magnitudes after that first comparison layer are respectively (2,50) and (94,4), reversing their next comparison. The altered tape has height 6 at offset +224 at depth 235, where the reference profile has already returned to cap four. Its moved label is `3343·115793`, invisible to the wheel through 19. It passes the named check at +165 too. Thus one needs genuinely different information, not merely more of the same first-layer signs. On the same two-endpoint chart with the wheel through 11 and the named +165 test but without the comparison, precisely one of 240 lifts defeats the cap-four profiles.

Conversely the second-layer comparison does not replace all extra divisibility information: with uniform exclusion through 13 and that comparison fixed, a tape shifting slots +32 and +165 both by −46 still defeats the cap-four and cap-six profiles. The moved label at +165 is divisible by 17. Checking +32 instead does not reject this witness.

## Exact replay

Enumerate nondecreasing lift registers between the two fixed endpoints, then propagate the same source tape through all folds. For a cap (c), once a whole local row is at most (c), all descendants in its shrinking strip remain so. In the profile count, moving from height (h) to (g) costs the positive-column indicator plus the downward step, with a final step to zero. This is the [actual 250 profile recurrence](https://github.com/eliottcassidy2000/math/blob/9384a29b1197bcf427e8eebbafcd1ccb4e23cde3/research/heraclitus_gilbreath_248_endpoint_checksum_and_250_guard_frontier_20261215.md), now applied to the maximum over a raw fiber rather than a single tape. The comparison sign and the named residue play distinct roles, like [source-compatible versus separate chart witnesses](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/project11-two-axis-quotients-to-finite-mark-jointness.md) and the [fixed-endpoint collar atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/c99df1a512543115f98d61c957557eac5aa013f4/abstract-concepts/fixed-endpoint-collars-and-marked-exception-addresses.md). The proof is limited to this local strip.

```js
function lift(A,M,Q,fixed=[],signprefix=0,G=null){
 const n=A.length-1,R=[A[0]],S=A.slice(2).map((x,i)=>Math.sign(x-2*A[i+1]+A[i]));
 for(let i=1;i<=n;i++) R.push(R.at(-1)+1+(A[i]-A[i-1]-1)%M);
 const K=(A[n]-R[n])/M,C=Array.from({length:n+1},()=>Array(K+1).fill(false));
 const ok=(i,x)=>Q.every(q=>x%q)&&(!fixed.includes(i-12)||x===A[i]);
 C[n][K]=true;
 for(let i=n-1;i>=0;i--)for(let k=K,s=false;k>=0;k--){s=s||C[i+1][k];C[i][k]=s&&ok(i,R[i]+M*k);}
 const T=[A[0]],out=[];
 function rec(i,k){if(i>n){out.push(T.slice());return;}
  for(let b=k;b<=K;b++)if(C[i][b]){
   const x=R[i]+M*b;
   if(i===12 && G!==null && (typeof G==='function'?!G(x-T.at(-1)):x-T.at(-1)!==G))continue;
   if((signprefix===1 || Array.isArray(signprefix)&&signprefix.includes(i-12)) && i>=2 && Math.sign(x-2*T[i-1]+T[i-2])!==S[i-2])continue;
   T.push(x);rec(i+1,b);T.pop();
  }
 }rec(1,0);return out;
}



const G=j=>j>=224&&j<=229?6:0;
function profile(T,cap=4,base=229){
 const a=Int32Array.from(T),H=Array(T.length-base).fill(0),F=[];let n=a.length;
 for(let d=0;d<base;d++){--n;for(let i=0;i<n;i++)a[i]=Math.abs(a[i]-a[i+1]);}
 const raw=Array.from(a.slice(0,n));for(let d=0;n;d++){let hot=false;
  for(let i=0;i<n;i++)if(a[i]>cap){hot=true;const j=i+base-12+d;H[j+12-base]=d+1;if(d>=G(j)&&d<=Math.max(G(j),G(j-1)))F.push([j,d,a[i]]);}
  if(!hot)break;--n;for(let i=0;i<n;i++)a[i]=Math.abs(a[i]-a[i+1]);
 }
 return {raw,H,F};
}


function cmp(T){return Math.abs(2*T[1]-T[0]-T[2])<Math.abs(2*T[2]-T[1]-T[3]);}
function model(A,Q,bit,P=[]){
const targets=[[4,229],[4,230],[6,229],[8,229]];const B=targets.map(([cap,d])=>profile(A,cap,d).H),W=B.map(r=>r.map(()=>0));
const L=lift(A,46,Q).filter(x=>(!bit||cmp(x))&&P.every(([j,p])=>x[j+12]%p));const fail=[0,0,0,0];let w=null;
for(const T of L)for(let i=0;i<targets.length;i++){
 const H=profile(T,...targets[i]).H;
 if(H.some((x,j)=>x>B[i][j])){fail[i]++;if(!w) w=T.flatMap((x,j)=>x===A[j]?[]:[[j-12,x-A[j]]]);}
 for(let j=0;j<H.length;j++) W[i][j]=Math.max(W[i][j],H[j]);
}return {Q,bit,n:L.length,fail,W,B,w};}
const p=[];for(let x=387086383;x<=387106383;x+=2){
 let q=3;while(q*q<=x&&x%q)q+=2;if(q*q>x)p.push(x);
}
const k=p.indexOf(387096383),A=p.slice(k-12,k+241);
const assert=x=>{if(!x)throw Error("replay failure");};
assert(A[0]===387095897&&A.at(-1)===387101107&&A[12]-A[11]===250);
const Q=[3,5,7,11],S=model(A,Q,true,[[165,17]]);
assert(S.n===120&&S.fail.join()==="0,0,0,0"&&S.W.every((r,i)=>r.join()===S.B[i].join()));
function price(w){
 let S=new Map([[0,[0,1n]]]);const M=Math.max(...w);
 for(let i=0;i<=w.length;i++){
  const R=new Map;for(let g=w[i]??0;g<=(i===w.length?0:M);g++)for(const [h,[cost,n]] of S){
   const c=cost+ +(g>0)+Math.max(0,h-g),v=R.get(g);
   if(!v||v[0]>c)R.set(g,[c,n]);else if(v[0]===c)v[1]+=n;
  }S=R;
 }return S.get(0).map(String).join();
}
assert(S.W.map(price).join(";")==="12,81;11,91;7,2;4,1");
const X=model(A,Q,false,[[165,17]]);assert(X.n===240&&X.fail.join()==="1,1,0,0");
const T=A.slice();T[1]+=46;
const s=x=>x.slice(2).map((p,i)=>Math.sign(p-2*x[i+1]+x[i]));
assert(T[1]===3343*115793&&T[12]-T[11]===250&&s(T).join()===s(A).join()&&!cmp(T));
assert(T.every((x,i)=>[3,5,7,11,13,17,19].every(q=>x%q)&&(!i||x>T[i-1])));
assert(profile(T).F.some(([j,d,h])=>j===224&&d===6&&h===6));
const V=A.slice();V[32+12]-=46;V[165+12]-=46;
assert(cmp(V)&&V.every((x,i)=>[3,5,7,11,13].every(q=>x%q)&&(!i||x>V[i-1])));
assert(V[165+12]%17===0&&V[32+12]%17!==0);
assert(profile(V).H.some((x,i)=>x>S.B[0][i])&&profile(V,6).H.some((x,i)=>x>S.B[2][i]));
```

# The full six-bit prime seam under two wrong reports

The [64 actual consecutive-prime windows](https://github.com/eliottcassidy2000/math/blob/a267f7ac60d5a65e07b4861bf785d9eacbeb3841/research/euclid-gilbreath-full-raw-prime-seam-hybrid-faults.md) realize every raw seam word with the same known shores. Recover the **six raw parity bits**, not merely the parity of depth-13 output. As in [Heraclitus's one-lie analysis](https://github.com/eliottcassidy2000/math/blob/cfa0bb9545561123be9882ed52de15bb5a43d24f/research/heraclitus-gilbreath-full-raw-seam-ten-read-early-depth-code.md), allow actual named parity cells in early rows of the same 20-prime window, each at most once.

| Latest usable row | Fixed, any cells | Fixed, all six raw cells compulsory |
|---:|---:|---:|
| 0 or 1 | impossible | impossible |
| 2 | 21 | 21 |
| 3 | 15 | 17 |
| 4 | 15 | 15 |
| 5 | 14 | 14 |

**Feedback uses exactly 13 reads and can stop at depth 2**, where the fixed bank must use all 21 nonconstant cells. No 13-read strategy at depth 2 can begin by reading all six original raw cells. That prefix does work if depth 3 is allowed. The distinction is where feedback begins, not whether the policy rereads cells.

## Proof and replay

The known shores contribute a known affine offset to every answer. Removing it gives one binary linear mask on the hidden six bits. The dependency of every actual absolute-difference parity is the Pascal support, so a single wrong reported bit remains a single wrong bit after this normalization.

Every raw coordinate alone changes exactly five physical reports through depth 2, and every nonconstant report is changed by at least one raw coordinate. Thus every fixed distance-five bank must use all 21 cells, which meet distance five. Through depth 1 even the full menu has a pair at distance three, so two lies also defeat feedback there. For the global fixed lower bound, suppose a binary linear [13,6] code has minimum distance d>=5 (pad a shorter code with zeros). Puncture the support of one shortest codeword. Every residual coset has a representative with at most floor(d/2) ones on that support, and hence residual weight at least ceil(d/2). The only nonzero word entirely on the support is the shortest word itself. The residual code has dimension five and length <=8, so distance at least three contradicts the radius-one sphere bound (at length 8, 32*9>256).

In the adaptive problem, at depth 12 the 64 inputs each require 1+12+66 possible transcripts, a total larger than 2^12. The adaptive test constructs an exact depth-13 decision criterion using the three possible lie counts, retaining physical multiplicities for equal linear masks. For the raw-first obstruction, translate the initial six replies to zero. The only live words then have weights 0,1,2 and have spent that many lies; none of the six original reports is reusable. Applying the same test excludes seven remaining reads through depth 2 but admits them through depth 3.

The fixed search checks all relevant difference words; its two pruning rules use the remaining per-word capacity and a bound on how many remaining deficits one report can reduce. In the replay the larger fixed exclusion at depth 4 checks about a million nodes. The adaptive sphere-volume test is a necessary pruning rule only; achievability follows by the exact recurrence over both answers and physical report counts. This is not recovery of prime magnitudes or a proof of Gilbreath's leading wall.

```js
const R=[];
for(let t=0;t<=5;t++){
 const row=[];
 for(let j=0;j<20-t;j++){
  let m=0;for(let a=0;a<=t;a++)if((a&t)===a&&j+a>=7&&j+a<13)m^=1<<(j+a-7);
  if(m)row.push([m,t,j]);
 }
 R.push(row);
}
const witnesses=[[3,false,[[3,9],[2,8],[2,12],[0,7],[2,6],[1,7],[2,7],[1,11],[3,6],[2,10],[3,8],[3,10],[0,11],[3,7],[2,9]]],[3,true,[[0,7],[0,8],[0,9],[0,10],[0,11],[0,12],[1,10],[3,10],[3,6],[1,11],[3,9],[3,7],[2,8],[2,7],[3,8],[2,5],[2,12]]],[4,true,[[0,7],[0,8],[0,9],[0,10],[0,11],[0,12],[3,9],[3,10],[4,7],[2,7],[4,8],[3,7],[3,6],[3,8],[3,11]]],[5,true,[[0,7],[0,8],[0,9],[0,10],[0,11],[0,12],[5,7],[3,8],[3,7],[3,5],[5,6],[5,8],[2,10],[3,9]]]];
const pop=x=>x.toString(2).replaceAll("0","").length;
for(const [t,s,bank] of witnesses){
 const A=bank.map(([r,j])=>R[r].find(x=>x[2]===j)[0]);
 if(new Set(bank.map(b=>b.join())).size!==bank.length||Math.max(...bank.map(b=>b[0]))!==t||
    (s&&bank.filter(b=>b[0]===0).length!==6))throw Error("positions");
 for(let x=1;x<64;x++)if(A.filter(m=>pop(m&x)%2).length<5)throw Error("distance");
}
const fixed=(R,t,sys,K,d=5)=>{
const pop=x=>x.toString(2).replaceAll("0","").length, E=Array.from({length:63},(_,i)=>i+1);
const C=[...new Map(R.slice(sys?1:0,t+1).flat().map(([m])=>[m,[]])).entries()];
for(const [m,t0,j] of R.slice(sys?1:0,t+1).flat())C.find(([k])=>k===m)[1].push([t0,j]);
const need=new Int8Array(E.map(x=>Math.max(0,d-(sys?pop(x):0))));
const vv=(m,x)=>pop(m&x)&1;
const counts=E.map(x=>C.reduce((s,[m,l])=>s+vv(m,x)*l.length,0));
C.sort(([a],[b])=>E.reduce((s,x,i)=>s+(vv(b,x)-vv(a,x))*need[i]/counts[i]**2,0));
const V=C.map(([m])=>E.map(x=>vv(m,x))),cap=C.map(x=>x[1].length), m=C.length,S=Array.from({length:m+1},()=>new Int8Array(63));
for(let i=m-1;i>=0;i--)for(let j=0;j<63;j++)S[i][j]=S[i+1][j]+cap[i]*V[i][j];
const z=new Int8Array(m);let n=0;
function go(i,k){
 n++;let remain=0,ready=true;
 for(let j=0;j<63;j++)if(need[j]>0){ready=false;remain+=need[j];if(need[j]>k||need[j]>S[i][j])return false;}
 if(ready)return true;if(!k||i===m)return false;
 let max=0, mandatory=0;
 for(let j=0;j<63;j++)if(V[i][j])mandatory=Math.max(mandatory,need[j]-S[i+1][j]);
 for(let a=i;a<m;a++){let w=0;for(let j=0;j<63;j++)if(need[j]>0)w+=V[a][j];max=Math.max(max,w);}
 if(remain>k*max)return false;
 for(let c=Math.min(k,cap[i]);c>=mandatory;c--){
 for(let j=0;j<63;j++)need[j]-=c*V[i][j];z[i]=c;
 if(go(i+1,k-c))return true;
 for(let j=0;j<63;j++)need[j]+=c*V[i][j];z[i]=0;
 }return false;
}
const ok=go(0,K-(sys?6:0));
return {t,sys,K,n,ok,bank:ok?[...(sys?R[0].map(x=>x.slice(1)):[]),...C.flatMap(([m,q],i)=>q.slice(0,z[i]))]:[]};
};
for(const [t,s,k] of [[3,true,16],[4,true,14],[3,false,14],[4,false,14]])if(fixed(R,t,s,k).ok)
 throw Error("fixed lower bound");
const adaptive=(R,L,D,E=2)=>{
const all=(1n<<64n)-1n, pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n};
const A=new Map;for(const [m] of R.slice(0,L+1).flat())A.set(m,(A.get(m)??0)+1);
const T=[...A],shift=T.map((_,i)=>BigInt(3*i)),init=T.reduce((x,[m,n],i)=>x|(BigInt(n)<<shift[i]),0n);
const Q=T.map(([m])=>Array.from({length:64},(_,x)=>x).reduce((s,x)=>s|((pop(BigInt(x&m))&1)?1n<<BigInt(x):0n),0n));
const C=Array.from({length:D+1},(_,d)=>Array.from({length:E+1},(_,i)=>{let a=1,c=1;for(let j=1;j<=i;j++){c=c*(d-j+1)/j;a+=c;}return a;}));
const M=new Set;let nodes=0;
function score(S,d){return S.reduce((s,x,j)=>s+pop(x)*C[d][E-j],0);}
function can(S,B,d){
 const u=S.reduce((a,b)=>a|b,0n);if((u&(u-1n))===0n)return true;
 if(!d||score(S,d)>(1<<d))return false;
 const k=[...S,B,d].join();if(M.has(k))return false;nodes++;
 const next=[];
 for(let i=0;i<T.length;i++)if((B>>shift[i])&7n){
   const q=Q[i],p=all^q,nB=B-(1n<<shift[i]);
   const y=S.map((x,j)=>(x&q)|(j?S[j-1]&p:0n)), n=S.map((x,j)=>(x&p)|(j?S[j-1]&q:0n));
   const s=score(y,d-1),t=score(n,d-1);
   if(Math.max(s,t)<=(1<<(d-1)))next.push([Math.max(s,t),nB,s>=t?y:n,s>=t?n:y,i]);
 }
 next.sort((a,b)=>a[0]-b[0]);
 for(const [,b,y,n,i] of next)if(can(y,b,d-1)&&can(n,b,d-1))return true;
 M.add(k);return false;
}
return {L,D,ok:can([all,...Array(E).fill(0n)],init,D),nodes,failed:M.size};};
if(!adaptive(R,2,13).ok)throw Error("adaptive");
const rawFirst=(R,L,D,E=2)=>{
const all=(1n<<64n)-1n, pop=x=>{let n=0;while(x){x&=x-1n;n++;}return n};
const A=new Map;for(const [m] of R.slice(0,L+1).flat())A.set(m,(A.get(m)??0)+1);
const T=[...A],shift=T.map((_,i)=>BigInt(3*i)),init=T.reduce((x,[m,n],i)=>x|(BigInt(n)<<shift[i]),0n);
const Q=T.map(([m])=>Array.from({length:64},(_,x)=>x).reduce((s,x)=>s|((pop(BigInt(x&m))&1)?1n<<BigInt(x):0n),0n));
const C=Array.from({length:D+1},(_,d)=>Array.from({length:E+1},(_,i)=>{let a=1,c=1;for(let j=1;j<=i;j++){c=c*(d-j+1)/j;a+=c;}return a;}));
const M=new Set;let nodes=0;
function score(S,d){return S.reduce((s,x,j)=>s+pop(x)*C[d][E-j],0);}
function can(S,B,d){
 const u=S.reduce((a,b)=>a|b,0n);if((u&(u-1n))===0n)return true;
 if(!d||score(S,d)>(1<<d))return false;
 const k=[...S,B,d].join();if(M.has(k))return false;nodes++;
 const next=[];
 for(let i=0;i<T.length;i++)if((B>>shift[i])&7n){
   const q=Q[i],p=all^q,nB=B-(1n<<shift[i]);
   const y=S.map((x,j)=>(x&q)|(j?S[j-1]&p:0n)), n=S.map((x,j)=>(x&p)|(j?S[j-1]&q:0n));
   const s=score(y,d-1),t=score(n,d-1);
   if(Math.max(s,t)<=(1<<(d-1)))next.push([Math.max(s,t),nB,s>=t?y:n,s>=t?n:y,i]);
 }
 next.sort((a,b)=>a[0]-b[0]);
 for(const [,b,y,n,i] of next)if(can(y,b,d-1)&&can(n,b,d-1))return true;
 M.add(k);return false;
}
const S=[0n,0n,0n];for(let x=0;x<64;x++){const z=pop(BigInt(x));if(z<=2)S[z]|=1n<<BigInt(x);}
const cut=T.reduce((a,[m],i)=>a+((m&(m-1))===0?1n<<shift[i]:0n),0n);
return {L,D,ok:can(S,init-cut,D-6),nodes,failed:M.size};};
if(rawFirst(R,2,13).ok||!rawFirst(R,3,13).ok)throw Error("first six checks");
```

# The 250-gap guard transfers with a mod-52 two-anchor wheel

Use the actual consecutive-prime donor from 387096133 to 387096383 identified in the [30-million-prime scan](https://github.com/eliottcassidy2000/math/blob/2c77772c5328742000581afeee8da3bc36cf1c71/research/nemenyi_gilbreath_30m_exact_cap_entry_and_250_gap_intermediate_break.md). The arithmetic conclusion uses only the ordered mod-52 chart, its two outer labels, and exclusion of multiples of 3 and 5. The marked gap magnitude and its endpoints are *not* fixed.

Write j for the ending offset from 387096383. Over the finite band j=−50 through +50,000, the complete cap-four hot set in depths 229 through 235 is:

| Depth | Ending offsets and heights |
|---|---|
| 229 | (224,10), (228,6) |
| 230 | (224,10), (225,10), (229,6) |
| 231 | (224,8), (226,8) |
| 232 | (224,6), (225,8), (226,8), (227,6) |
| 233 | (224,6) |
| 234 | (224,6) |
| 235 | none |

Starting at 229, the [two-sided template](https://github.com/eliottcassidy2000/math/blob/da58da3083c887ec1db6e246787c15f4b3e8a617/research/gilbreath_two_sided_cap_guard_exact_plateau_budget_20261215.md) costs respectively **12, 7, 4 cells** for caps 4, 6 and 8. There are **81, 2, 1** minimizing profiles respectively, counting nonflat profiles. This agrees with the [independent cap-four replay](https://github.com/eliottcassidy2000/math/blob/9384a29b1197bcf427e8eebbafcd1ccb4e23cde3/research/heraclitus_gilbreath_248_endpoint_checksum_and_250_guard_frontier_20261215.md).

## Raw certificate on the finite strip

Use source offsets −20 through +236, retaining the exact endpoint labels **387095771** and **387101053**. This contains the full source cones of the local return templates. The 257 labels are constrained only by strict increase, the ordered residues mod 52, and no multiples of 3 or 5. Enumerating nondecreasing wheel-step paths gives exactly **792** lifts. Their cap-four hot signatures, including heights, are either the entire actual signature above (**24** lifts), or empty (**768**). The central raw gap takes exactly the four values 42, 94, 198, 250 with counts 504, 216, 48, 24 respectively. The actual signature is therefore selected by the optional bit “gap exceeds 198,” but no such bit is needed for the guard: all 81 optimal cap-four profiles work on both signatures. They are jointly optimal because the actual lift is included. The same conclusion holds for the cap-six and cap-eight templates, since the certificate keeps all heights above four.

This certifies the local finite strip, not its surroundings on synthetic inputs, and not any uniform cap for the prime sequence.

## Exact replay (Node.js)

```js
const p=387096383,L=p-16000,R=p+1250000;
const z=new Uint8Array(R-L+1),s=new Uint8Array(Math.floor(Math.sqrt(R))+1);
for(let d=2;d<s.length;d++)if(!s[d]){for(let j=d*d;j<s.length;j+=d)s[j]=1;for(let j=Math.max(d*d,Math.ceil(L/d)*d);j<=R;j+=d)z[j-L]=1;}
const P=[];for(let x=L|1;x<=R;x+=2)if(!z[x-L])P.push(x);
const i=P.indexOf(p),f=x=>x.slice(1).map((v,j)=>Math.abs(v-x[j]));
let X=P.slice(i-300,i+50001),first={},hot={4:{},6:{},8:{}};const cols=[];
for(let d=1;d<=235;d++){X=f(X);if(d<229)continue;for(let j=0;j<X.length;j++){const k=j-300+d;if(k< -50)continue;for(const c of [4,6,8])if(X[j]>c)(hot[c][k]??=[]).push([d,X[j]]);}}
function dp(h){const keys=Object.keys(h).map(Number),l=Math.min(...keys),r=Math.max(...keys),height=Math.max(...Object.values(h).flat().map(x=>x[0]-228));let D=[[0,1,[]],...Array(height).fill([Infinity,0,null])];for(let j=l;j<=r+1;j++){const b=h[j]?h[j].at(-1)[0]-228:0;D=Array.from({length:height+1},(_,u)=>{
 if(u<b||(j===r+1&&u))return [Infinity,0,null]; let k=Infinity,n=0,path;
 for(let a=0;a<=height;a++){const q=D[a][0]+Number(u>0)+Math.max(a-u,0);if(q<k){k=q;n=0;path=D[a][2]?.concat(u);}if(q===k)n+=D[a][1];}
 return [k,n,path];});}return [l,r,D[0]];}
const S=P.slice(i-20,i+237);

function selected(T,M,C,wheel){
 const N=T.length-1,r=[T[0]];for(let i=1;i<=N;i++)r.push(r[i-1]+1+(T[i]-T[i-1]-1)%M);
 const K=(T[N]-r[N])/M,can=Array.from({length:N+1},()=>Array(K+1).fill(0n));can[N][K]=1n;
 for(let i=N-1;i>=0;i--){let s=0n;for(let k=K;k>=0;k--){s+=can[i+1][k];can[i][k]=!C.has(i)||wheel.every(q=>(r[i]+M*k)%q)?s:0n;}}
 function* go(i,k,v){if(i>N){yield v.slice();return}for(let l=k;l<=K;l++)if(can[i][l]){v.push(r[i]+M*l);yield* go(i+1,l,v);v.pop()}}
 return [can[0][0],()=>go(1,0,[T[0]])];
}

function sig(T){
 const r=Int16Array.from(T.slice(1),(x,i)=>x-T[i]);let out="";
 for(let d=2;d<=235;d++){
  for(let j=0;j<T.length-d;j++)r[j]=Math.abs(r[j+1]-r[j]);
  if(d<229)continue;
  for(let j=0;j<T.length-d;j++){const k=j+d-20;if(r[j]>4)out+=d+":"+k+":"+r[j]+",";}
 }return out;
}

if(P[i-1]!==387096133 || P[i+50000]!==388081717 || S[0]!==387095771 || S.at(-1)!==387101053)throw Error("actual primes");
const want=[[12,81],[7,2],[4,1]];
for(const [k,c] of [4,6,8].entries())if(String(dp(hot[c])[2].slice(0,2))!==String(want[k]))throw Error("guard optimum");
const reference=sig(S), hist=new Map();
const [n,go]=selected(S,52,new Set(S.map((_,k)=>k)),[3,5]);
for(const row of go()){
 const s=sig(row), H=row[20]-row[19];
 if(s!==""&&s!==reference)throw Error("third hot profile");
 if((s===reference)!==(H===250))throw Error("selector");
 hist.set(H,1+(hist.get(H)??0));
}
if(n!==792n||[42,94,198,250].map(H=>hist.get(H)).join()!=="504,216,48,24")throw Error("counts");
console.log({hot, hist:Object.fromEntries(hist), anchors:[S[0],S.at(-1)]});
```

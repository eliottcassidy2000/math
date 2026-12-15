# Two raw anchors certify the three local returns at the 288 prime gap

Independently sieve the actual gap 288 from **1294268491** to **1294268779**. Use ending offsets from the latter prime. In the band −60 through +60,000 (last prime 1295530267), the last cap-four violation is height 6 at depth 263 and offset +100, and depth 264 is cold. The +64 cone at depth 245 has height 30. The [straight-edge counterexample](https://github.com/eliottcassidy2000/math/blob/dc012684644f9b88daf182e3ab6ae8d06cdf2bee/research/nemenyi_gilbreath_288_gap_two_cold_edges_hidden_interior_exact_cut.md) explains why boundary-only checks miss the interior.

For the [two-sided return template](https://github.com/eliottcassidy2000/math/blob/da58da3083c887ec1db6e246787c15f4b3e8a617/research/gilbreath_two_sided_cap_guard_exact_plateau_budget_20261215.md), taking depth 245 as baseline gives these exact local prices. Counts include nonflat minimum cutoffs:

| Cap | Positive-depth guard cells | Minimum profiles |
|---:|---:|---:|
| 4 | 147 | 4,134,380,395,485,600 |
| 6 | 111 | 2,763,839,478,400 |
| 8 | 91 | 22,835,772,960 |

The dynamic program counts minimizing paths by tracking the previous cutoff height, charging one for a positive new cutoff and one for each downward step. Cutoffs are at least one beyond the last hot relative depth in each column. Heights above the overall maximum requirement cannot minimize: clipping to the maximum retains every requirement and strictly reduces downward variation on an excursion that exceeds it. Similarly the outermost positive runs can be trimmed to the first and last required columns. The replay uses exact integer multiplicities.

## Raw certificate and hostile modulus test

Keep the 413 raw prime slots −264 through +148, with exact outer labels **1294262657** and **1294271569**. Keep only the ordered residues mod **68**, strict increase, and avoidance of multiples of 3, 5, or 7. There are **432** increasing lifts. Exactly 72 reproduce every height above four, over the entire observed local folded strip of depths 245–264. The other 360 are already cap four on the strip. Thus all minimum templates in the table work on the full local fiber, without fixing the donor gap or either of its endpoints. If exact hot heights matter, the donor value separates the classes: 84, 152, 220 occur in the cold class (144, 72, 144 lifts), and 288 alone in the reference class (72 lifts). This does not assert that low heights are reconstructed.

Modulus 62 with the same two anchors and three wheel primes does **not** certify the exact cap-four hot-depth profile: shift only source slots −157 and −136 by −62. The lift is still strictly increasing and survives the wheel, but gains height 6 at (depth 254, offset +112), past the actual last hot depth at that offset. This is a synthetic lift and does not claim that every 147-cell template fails for that modulus.

This proves a finite local certificate, not a cap outside the checked band or at future record gaps.

## Node.js replay

```js
const p=1294268779,L=p-16000,R=p+1700000;
const z=new Uint8Array(R-L+1),s=new Uint8Array(Math.floor(Math.sqrt(R))+1);
for(let d=2;d<s.length;d++)if(!s[d]){for(let j=d*d;j<s.length;j+=d)s[j]=1;for(let j=Math.max(d*d,Math.ceil(L/d)*d);j<=R;j+=d)z[j-L]=1;}
const P=[];for(let x=L|1;x<=R;x+=2)if(!z[x-L])P.push(x);
const i=P.indexOf(p),f=x=>x.slice(1).map((v,j)=>Math.abs(v-x[j]));
let X=P.slice(i-400,i+60001),hot={4:{},6:{},8:{}};const cols=[];
for(let d=1;d<=264;d++){X=f(X);if(d<245)continue;for(let j=0;j<X.length;j++){const k=j-400+d;if(k< -60)continue;for(const c of [4,6,8])if(X[j]>c)(hot[c][k]??=[]).push([d,X[j]]);}}
function dp(h){const keys=Object.keys(h).map(Number),l=Math.min(...keys),r=Math.max(...keys),height=Math.max(...Object.values(h).flat().map(x=>x[0]-244));let D=[[0,1n,[]],...Array(height).fill([Infinity,0n,null])];for(let j=l;j<=r+1;j++){const b=h[j]?h[j].at(-1)[0]-244:0;D=Array.from({length:height+1},(_,u)=>{
 if(u<b||(j===r+1&&u))return [Infinity,0n,null]; let k=Infinity,n=0n,path;
 for(let a=0;a<=height;a++){const q=D[a][0]+Number(u>0)+Math.max(a-u,0);if(q<k){k=q;n=0n;path=D[a][2]?.concat(u);}if(q===k)n+=D[a][1];}
 return [k,n,path];});}return [l,r,D[0]];}
const limits=[Math.min(...Object.keys(hot[4]).map(Number))-264,Math.max(...Object.keys(hot[4]).map(Number))+1],S=P.slice(i+limits[0],i+limits[1]+1);

function selected(T,M,C,wheel){
 const N=T.length-1,r=[T[0]];for(let i=1;i<=N;i++)r.push(r[i-1]+1+(T[i]-T[i-1]-1)%M);
 const K=(T[N]-r[N])/M,can=Array.from({length:N+1},()=>Array(K+1).fill(0n));can[N][K]=1n;
 for(let i=N-1;i>=0;i--){let s=0n;for(let k=K;k>=0;k--){s+=can[i+1][k];can[i][k]=!C.has(i)||wheel.every(q=>(r[i]+M*k)%q)?s:0n;}}
 function* go(i,k,v){if(i>N){yield v.slice();return}for(let l=k;l<=K;l++)if(can[i][l]){v.push(r[i]+M*l);yield* go(i+1,l,v);v.pop()}}
 return [can[0][0],()=>go(1,0,[T[0]])];
}


const cap=(row,cut=4)=>{
 const r=Int16Array.from(row.slice(1),(x,i)=>x-row[i]);let h="",err=null,exact=true, last=0, signature=[];
 for(let d=1;d<=264;d++){
  if(d>1)for(let j=0;j<row.length-d;j++)r[j]=Math.abs(r[j+1]-r[j]);
  if(d<245)continue;
  for(let j=0;j<row.length-d;j++){const k=j+d+limits[0],actual=hot[cut][k]?.find(v=>v[0]===d)?.[1]??0;if(r[j]>cut){h+=d+":"+k+":"+r[j]+",";const allowed=hot[cut][k]?.at(-1)?.[0]??244;if(d>allowed&&!err)err=[d,k,r[j]];}if((r[j]>cut?r[j]:0)!==actual)exact=false;}
 }return {h,err,exact};
};

const want=[[147,4134380395485600n],[111,2763839478400n],[91,22835772960n]];
for(const [j,q] of [4,6,8].entries()){
 const x=dp(hot[q])[2];if(x[0]!==want[j][0]||x[1]!==want[j][1])throw Error("profile optimum");
}
if(P[i-1]!==1294268491||P[i+60000]!==1295530267||String(limits)!=="-264,148"||S[0]!==1294262657||S.at(-1)!==1294271569)throw Error("anchors");
const baseline=cap(S);const [count,go]=selected(S,68,new Set(S.map((_,j)=>j)),[3,5,7]);
const groups=new Map();
for(const row of go()){
 const v=cap(row),donor=row[264]-row[263];
 if(v.err||(v.h!==""&&v.h!==baseline.h)||(v.exact!==(donor===288)))throw Error("wrong chart");
 groups.set(donor,1+(groups.get(donor)??0));
}
if(count!==432n||[84,152,220,288].map(x=>groups.get(x)).join()!=="144,72,144,72")throw Error("fiber count");
const bad=S.slice();
for(const j of [-157,-136])bad[j+264]-=62;
if(bad.some((x,j)=>[3,5,7].some(q=>x%q===0)||(j>0&&x<=bad[j-1]))||String(cap(bad).err)!=="254,112,6")throw Error("mod-62 counterexample");
console.log(want.map(([a,b])=>[a,String(b)]),Object.fromEntries(groups));

```

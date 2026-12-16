# Exactly 160 rows in the best genuinely mixed complement-union bank

[Kaczynski's fixed-bank result](https://github.com/eliottcassidy2000/math/blob/dcb645f15b1ad60d648307be182a55de8fb221a9/research/gilbreath-thirteen-wheel-166-bank-mixed-exchange-barriers.md) proves that the only 166-row banks in the union of Brouwer's published thirteen-label six-sets and their exact complements are the pure sides. **The exact maximum with at least one row from each side is 160.** There are exactly two mixed optima. Each uses the unique degree-seven block on one side and all 159 blocks compatible with it on the other. It is the 55th block in Brouwer's one-based file order. The complements exchange these optima.

This concerns the fixed aligned union, not arbitrary replacements, other alignments, the 166–198 unrestricted compiler bracket, or prime gaps.

## From the matching to a quantitative test

Use [Brouwer's primary data](https://aeb.win.tue.nl/codes/cwc/d4/a13.4.6.166H). Cross-conflicts are precisely pairs of six-sets with intersection at most one, with one six-set interpreted on the complemented side. Following Kaczynski, match all 166 pairs and contract, directing each conflict from its left endpoint to its right endpoint. Every legal selection marks each contracted vertex L (left chosen), R (right chosen), or D (neither chosen), with no L-to-R arc. Both choices at one vertex are forbidden by the matching.

Forcing left u and right v (necessarily without an arc u→v) costs exactly the least number of vertices other than u,v hitting all directed u-to-v paths. One direction follows by following the path until it leaves L. For the other direction, delete a minimum cut and put exactly the reachable vertices on the left and the rest on the right. Use vertex splitting with capacity one per interior vertex, infinite arc capacities (166+1 suffices), source u-out and sink v-in. Thus an integer max flow certifies the cost; truncating at seven is sufficient.

The 25,600 legal forced pairs all have flow at least six. Exactly 317 reach six rather than seven; these are exactly the legal pairs with left endpoint the unique degree-seven block or right endpoint its copy. The graph is symmetric before contraction, so the right block is also unique. A mixed bank with both sides of size at least two contains a forced pair using neither special endpoint and must already lose seven rows. Equality at 160 must therefore have a singleton side; its other side is forced to contain all 159 compatible rows. This also proves existence without extracting a residual cut.

The directed matching contraction here preserves not just whether mixing is possible at full size, but the exact cost of allowing two named opposite choices. This is the contact-address analogue of retaining a named Ferrers slot, not a transfer to the distinct 3617 tiling-replacement model.

## Replay

Download Brouwer's plain-text bank linked above, then run the following as Node.js with its filename as argument. All capacities and masks are integers.
```js
const raw=require('node:fs').readFileSync(process.argv[2],'utf8').split(/\r?\n/).map(x=>x.trim()).filter(x=>/^[0-9a-f]+$/i.test(x)).join('');
const A=raw.match(/.{4}/g).map(x=>parseInt(x,16));
function certify(A){
const n=A.length, pc=new Uint8Array(8192);
for(let i=1;i<8192;i++)pc[i]=pc[i>>1]+(i&1);
const E=A.map(a=>A.flatMap((b,j)=>pc[a&b]<=1?[j]:[])),M=new Int16Array(n).fill(-1);
function aug(i,S){for(const j of E[i])if(!S[j]){S[j]=1;if(M[j]<0||aug(M[j],S)){M[j]=i;return true;}}return false;}
for(let i=0;i<n;i++)if(!aug(i,new Uint8Array(n)))throw Error('matching');
const G=E.map(L=>L.map(j=>M[j]));
if(n!==166||new Set(A).size!==n||A.some(x=>pc[x]!==6||A.some(y=>x!==y&&pc[x&y]>4)))throw Error('bank');
const hn=new Int16Array(2*n).fill(-1),dest=[],nxt=[],cap=[];
function arc(i,j,v){dest.push(j);nxt.push(hn[i]);cap.push(v);hn[i]=dest.length-1;dest.push(i);nxt.push(hn[j]);cap.push(0);hn[j]=dest.length-1;}
for(let i=0;i<n;i++){arc(i,n+i,1);for(const j of G[i])if(i!==j)arc(n+i,j,n+1);}
const ct=Uint16Array.from(cap),dist=new Int16Array(2*n),todo=new Int16Array(2*n),work=new Int16Array(2*n);
function flow(s,t,budget){ ct.set(cap);let f=0;
 while(f<budget){dist.fill(-1);dist[s]=0;todo[0]=s;let h=0,k=1;
 for(;h<k;h++){const i=todo[h];for(let a=hn[i];a>=0;a=nxt[a]){const j=dest[a];if(ct[a]&&dist[j]<0){dist[j]=dist[i]+1;todo[k++]=j;}}}
 if(dist[t]<0)break;
 work.set(hn);
 function send(i,x){if(i===t)return x;for(;work[i]>=0;work[i]=nxt[work[i]]){const a=work[i],j=dest[a];if(ct[a]&&dist[j]===dist[i]+1){const y=send(j,Math.min(x,ct[a]));if(y){ct[a]-=y;ct[a^1]+=y;return y;}}}return 0;}
 for(let y;f<budget&&(y=send(s,budget-f));)f+=y;
 }
 return f;
}
let upper=Math.min(...E.map(x=>x.length))-1,pairs=0,less=[],equal=[];
for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(!G[i].includes(j)){pairs++;const f=flow(n+i,j,upper+1);if(f<upper)less.push([i,j,f]);if(f<=upper)equal.push([i,j,f]);if((f===upper)!==(i===54||j===M[54]))throw Error('equality');}
return {n,pairs,upper,less,equal:equal.length,mins:E.map(x=>x.length).flatMap((d,i)=>d===upper+1?[i]:[]),deg:E.reduce((h,x)=>(h[x.length]=(h[x.length]??0)+1,h),{})};}
const r=certify(A);
if(r.n!==166||r.pairs!==25600||r.upper!==6||r.less.length||r.equal!==317||r.mins.join()!=='54')throw Error(JSON.stringify(r));
console.log(r);
```

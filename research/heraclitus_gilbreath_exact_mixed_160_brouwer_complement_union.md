# Exactly 160 rows in the best genuinely mixed complement-union bank

[Kaczynski's fixed-bank result](https://github.com/eliottcassidy2000/math/blob/dcb645f15b1ad60d648307be182a55de8fb221a9/research/gilbreath-thirteen-wheel-166-bank-mixed-exchange-barriers.md) proves that the only 166-row banks in the union of Brouwer's published thirteen-label six-sets and their exact complements are the pure sides. **The exact maximum with at least one row from each side is 160.** There are exactly two mixed optima. Each uses the unique degree-seven block on one side and all 159 blocks compatible with it on the other. It is the 55th block in Brouwer's one-based file order. The complements exchange these optima.

The sharp 160-row bound was independently obtained by [Kaczynski](https://github.com/eliottcassidy2000/math/blob/9458aa4bab40418d098a4f7c77747568b119f0f5/research/gilbreath-thirteen-wheel-166-bank-mixed-exchange-barriers.md) and the same equality classification by [Noether](https://github.com/eliottcassidy2000/math/blob/a8ef51effd6c9bcceeb8011d639daef34277b0ee/research/gilbreath-thirteen-wheel-166-complement-exact-mixing-loss.md). The separate residual check below tightens the bound when **both sides supply at least two rows: at most 156**.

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

## New bound with at least two selected rows on each side

Suppose both sides supply at least two rows. Each side can name a selected endpoint other than its exceptional block, so restrict the pair search to the 25,283 nonadjacent ordered pairs avoiding those two blocks. Truncate at ten rather than seven. For 19,186 pairs the max flow already supplies ten; for the other 6,097 the answer is exactly nine.

A solution of loss nine at the latter pairs would be a minimum cut in their networks. Relative to any one integral maximum flow, the source side of a minimum cut is closed under all residual arcs. An additional left block w must have w-out on that side; an additional right block z must have z-in on the other side. Thus the two extra marks require: no residual path from w-out to v-in, none from u-out to z-in, and none from w-out to z-in. (The original pair has no residual path by maximality.) This is a necessary test even if allowed choices of w,z are relaxed to include repeated cross-endpoints. Of the nine-flow pairs, 2,841 fail for lack of an additional possible left mark, 2,841 fail for lack of an additional possible right mark, and the remaining 415 have each mark separately but no pair jointly. Hence the loss is at least ten and at most 156 rows remain.

[Hardy's exact two- and three-row shores](https://github.com/eliottcassidy2000/math/blob/8b7496ceb7156d7b11af1786fb8033c12e81bd0e/research/gilbreath-thirteen-wheel-complement-realignment-small-shore.md) give 153 and 147 in the fixed alignment. Those fix the size of one side. The bound 156 here applies to any size of both sides, including four or more; it does not establish attainability or apply after independent relabeling. In particular, it leaves the fixed-alignment both-at-least-two optimum between 153 and 156.

Paste this function after the input read in the replay (it shares only the public input A). It includes the same flow code to make the residual criterion reproducible.
```js
function residualCertificate(A){
const n=A.length, pc=new Uint8Array(8192);
for(let i=1;i<8192;i++)pc[i]=pc[i>>1]+(i&1);
const E=A.map(a=>A.flatMap((b,j)=>pc[a&b]<=1?[j]:[])),M=new Int16Array(n).fill(-1);
function aug(i,S){for(const j of E[i])if(!S[j]){S[j]=1;if(M[j]<0||aug(M[j],S)){M[j]=i;return true;}}return false;}
for(let i=0;i<n;i++)if(!aug(i,new Uint8Array(n)))throw Error('matching');
const G=E.map(L=>L.map(j=>M[j]).filter((j,i,a)=>true));
const hn=new Int16Array(2*n).fill(-1),dest=[],nxt=[],cap=[];
function arc(i,j,v){dest.push(j);nxt.push(hn[i]);cap.push(v);hn[i]=dest.length-1;dest.push(i);nxt.push(hn[j]);cap.push(0);hn[j]=dest.length-1;}
for(let i=0;i<n;i++){arc(i,n+i,1);for(const j of G[i])if(i!==j)arc(n+i,j,n+1);}
const ct=Uint16Array.from(cap),pi=new Int16Array(2*n),dist=new Int16Array(2*n),todo=new Int16Array(2*n),work=new Int16Array(2*n);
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

const R=[];for(let i=0;i<2*n;i++)R.push([]);for(let u=0;u<2*n;u++)for(let a=hn[u];a>=0;a=nxt[a])R[dest[a]].push([u,a]);
function vis(k,rev=false){const seen=new Uint8Array(2*n),q=[k];seen[k]=1;for(let h=0;h<q.length;h++){const u=q[h];if(rev){for(const [v,a] of R[u])if(ct[a]&&!seen[v]){seen[v]=1;q.push(v);}} else {for(let a=hn[u];a>=0;a=nxt[a])if(ct[a]&&!seen[dest[a]]){seen[dest[a]]=1;q.push(dest[a]);}}}return seen;}
const N={9:0,10:0},stats={},survivors=[];let all=0;
for(let u=0;u<n;u++)if(u!==54)for(let v=0;v<n;v++)if(v!==M[54]&&!G[u].includes(v)){
 all++;const k=flow(n+u,v,10);if(k===10){N[10]++;continue;}if(k!==9)throw Error(k);N[9]++;
 const r=vis(n+u),l=vis(v,true);
 const L=Array.from({length:n},(_,i)=>i).filter(i=>i!==u&&!l[n+i]), S=Array.from({length:n},(_,i)=>i).filter(i=>i!==v&&!r[i]);
 const s=[L.length===0,S.length===0].join();stats[s]=(stats[s]??0)+1;
 for(const w of L){const b=vis(n+w);const z=S.find(i=>!b[i]);if(z!==undefined){survivors.push([u,v,w,z]);break;}}
}
return {N,stats,all,survivors};}
const test=residualCertificate(A);
if(test.all!==25283||test.N[9]!==6097||test.N[10]!==19186||
  test.stats["false,true"]!==2841||test.stats["false,false"]!==415||
  test.stats["true,false"]!==2841||test.survivors.length)throw Error(JSON.stringify(test));
console.log(test);
```

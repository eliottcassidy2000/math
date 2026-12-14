# A non-meet-closed 53-lane insurance layout retains the calibrated 35

The [51–54 fixed-extension bracket](https://github.com/eliottcassidy2000/math/blob/03e506900366b8f642f25e9299bdf5b454d0729d/research/fermat_pascal_paired_erasure_extension_51_to_54_20261214.md) for prime 84,047 improves to **51–53**. Starting from that 54-lane layout, remove **121, 376, 378** and add **90, 94**. All original 35 lanes remain. Without loss the new floor is **41**. After each of the 53 possible single losses the exact floor is at least **35**. The histogram is 35:7, 37:11, 39:25, 40:1, 41:9. This is genuinely outside the [meet-preserving local search](https://github.com/eliottcassidy2000/math/blob/a4128672ce5256963cba108f21f3b9f60a4466ce/research/hardy_gilbreath_pascal_54_lane_fixed_extension_local_53_obstruction_20261214.md): it reads 56 and 90 but not their meet 24.

## Verify a non-meet-closed chart without filling any syndrome holes

Retain the complete *original 54-lane* meet-closed system as a scaffold, even when some of its bits are not queried in the new layout. For any erasure outcome, enumerate the missing scaffold bit values and use inverse zeta to obtain exact bucket parities. In each old bucket tag outputs by their two new memberships. Compute the minimum bucket size-weight for each of the eight states (old parity, new two-bit syndrome) by XOR subset DP. Then convolve the buckets over the new two-bit syndrome. Erasing a new lane permits either value of its syndrome coordinate. The first replay implements exactly this algorithm, verifies all erasures independently of the search, and finds no valid single deletion of a nonoriginal lane from the new 53.

## A complete non-meet-restricted neighborhood check

There are 19 optional original scaffold lanes. Test one deletion, two deletions and one addition, or three deletions and two additions; additions are from any of the 458 addresses outside the scaffold. This enumerates the whole neighborhood, without requiring meet closure. The second replay checks all 78,318 two-delete/one-add candidates (best guaranteed weight 33), all one-delete candidates (none qualifies), and finds exactly one successful three-delete/two-add candidate: the witness above.

For the latter search, fix one old bucket-parity word after an erasure hypothesis, with baseline weight w. For each odd bucket one may pick any single coordinate; its possible two-bit tags generate the *free* syndrome set by XOR sum over the odd buckets. Weight w+2 adds exactly one within-bucket pair, so the possible additional tags are the XOR of the free set with the union of within-bucket pair tags. These are exact: a pair may be applied to any minimum word, and any word of weight w+2 differs from a minimum word by one pair. Every remaining two-bit syndrome is reachable with at most two within-bucket pairs, because the two new rows are independent modulo the full scaffold and such pairs span its kernel. This gives the exact score tiers w,w+2,w+4.

Pruning is rigorous: if a hypothesized old loss has w<31, two more reads cannot reach 35. If w=31 or 32 and a proposed new lane splits an odd bucket, there is a free two-point syndrome line. One further pair direction then reaches all four syndromes (or all were already free), so +4 is impossible. Losing either of the two new lanes separately is checked with the exact one-bit variant. These cuts leave 319,465 pairs requiring the two-bit test. A 52-lane solution retaining the published 35 and using at most two lanes outside the 54-lane scaffold would extend to a successful 53 in this neighborhood by adding back a removed scaffold lane. The only such 53 fails every allowed single deletion, so this entire class of 52s is excluded. This is not a global lower bound of 53; layouts with more new lanes may work.

Archive moves: [exact versus noisy traces](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces) keeps the erased input distinct from the measured syndrome; [fixed-fiber ledgers](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger) retains the old partition as a scaffold even when its own values are partly hidden; [marked-lattice precision](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice) carries the two membership bits jointly. As before this is a particular finite free-input certificate, not an all-depth prime-wall claim.

## Exact replay

```js

const N=8192,L=512,B=8,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){p.push(x);for(let j=x*x;j<s.length;j+=x)s[j]=1;}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++) for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
let row=lane.slice();for(let j=1;j<L;j*=2) for(let u=0;u<L;u++)if(u&j)row[u]^=row[u^j];


const initQ=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511];
const pc=x=>{let j=0;for(;x;x&=x-1n)j++;return j;};
function score(Q){
 const s=Q.length;let y=0n;const rows=[];
 for(let i=0;i<s;i++){
  let f=1n<<BigInt(i),u=Q[i];for(let j=0;j<i;j++)if((u&Q[j])===Q[j])f^=rows[j];
  rows.push(f);
  let r=lane[u];for(let j=0;j<i;j++)if((u&Q[j])===Q[j])r^=Number((y>>BigInt(j))&1n);
  if(r)y|=1n<<BigInt(i);
 }
 const C=Array(s).fill(0n);
 for(let i=0;i<s;i++)for(let j=0;j<=i;j++)if((rows[i]>>BigInt(j))&1n)C[j]|=1n<<BigInt(i);
 const raw=pc(y),vals=C.map((m,i)=>pc(y^m)),guar=Math.min(raw,...vals);
 return {raw,guar,worst:Q.filter((x,i)=>vals[i]===guar)};
}


const Q=[8,9,10,40,41,42,56,57,58,72,73,74,76,78,104,105,106,108,120,121,122,168,170,184,185,186,187,232,236,248,249,250,251,252,253,254,255,296,297,312,313,360,361,362,376,378,504,505,506,507,508,509,510,511];
const witness=(()=>{

const old=[8,9,10,40,41,42,56,57,58,72,73,74,76,78,104,105,106,108,120,121,122,168,170,184,185,186,187,232,236,248,249,250,251,252,253,254,255,296,297,312,313,360,361,362,376,378,504,505,506,507,508,509,510,511],drop=[121,376,378],added=[90,94],keep=old.filter(x=>!drop.includes(x)).concat(added).sort((a,b)=>a-b),n=old.length;
const bit=Array.from({length:n},(_,i)=>1n<<BigInt(i)), deps=old.map((v,i)=>old.slice(0,i).reduce((z,w,j)=>(v&w)===w?z|bit[j]:z,0n));
function inv(b){let a=0n;for(let i=0;i<n;i++)if((+(!!(b&bit[i]))^(pc(a&deps[i])&1)))a|=bit[i];return a;}
const full=inv(old.reduce((s,v,i)=>lane[v]?s|bit[i]:s,0n)),basis=bit.map(inv);
const T=old.map(()=>[0,Infinity,Infinity,Infinity,Infinity,Infinity,Infinity,Infinity]);
for(let x=0;x<512;x++){
 const j=old.findIndex(w=>(x&w)===x),s=4+ +( (x&90)===x )+2*(+( (x&94)===x ));
 const a=T[j].slice();
 for(let i=0;i<8;i++)T[j][i^s]=Math.min(T[j][i^s],a[i]+1);
}
const goal=lane[90]+2*lane[94];
function check(erased){
 const choices=old.filter(v=>!keep.includes(v)||erased.includes(v));let H=[full];
 for(const z of choices){const q=basis[old.indexOf(z)];H=H.concat(H.map(x=>x^q));}
 let best=Infinity;
 for(const h of H){
  let dp=[0,Infinity,Infinity,Infinity];
  for(let i=0;i<n;i++){
    const a=+(!!(h&bit[i]))*4,q=[Infinity,Infinity,Infinity,Infinity];
    for(let j=0;j<4;j++)for(let l=0;l<4;l++)q[j^l]=Math.min(q[j^l],dp[j]+T[i][a+l]);
    dp=q;
  }
  for(let k=0;k<4;k++)if(added.every((v,j)=>erased.includes(v)||((k^goal)>>j&1)===0))best=Math.min(best,dp[k]);
 }
 return best;
}
const vals=keep.map(e=>check([e])),freq={};for(const v of vals)freq[v]=(freq[v]||0)+1;
const non=[];for(const x of keep)for(const y of keep)if(x<y&&!keep.includes(x&y))non.push([x,y,x&y]);
let deletions=0;for(const e of keep)if(!initQ.includes(e)){
 deletions+=+(keep.filter(f=>f!==e).every(f=>check([e,f])>=35));
}
return ({size:keep.length,whole:check([]),worst:Math.min(...vals),freq,non:non.slice(0,8),deletions,drop,added});
})();
if(witness.whole!==41||witness.worst!==35||witness.deletions!==0)throw Error("witness");
const one=(()=>{

function calc(Q){
 const n=Q.length,inv=[],req=[],zc=[];let syn=0n;const bit=Array.from({length:n},(_,i)=>1n<<BigInt(i));
 for(let i=0;i<n;i++){
    let deps=0n;for(let j=0;j<i;j++)if((Q[i]&Q[j])===Q[j])deps|=bit[j];
    req.push(deps);
    if((pc(deps&syn)&1)!==lane[Q[i]])syn|=bit[i];
 }
 for(let j=0;j<n;j++){let c=bit[j];for(let i=j+1;i<n;i++)if(pc(req[i]&c)&1)c|=bit[i];inv.push(c);}
 for(let y=0;y<512;y++){let j=Q.findIndex(x=>(x&y)===y);if(j<0)throw Error("uncovered");zc[y]=bit[j];}
 const chart=[];
 for(let x=0;x<512;x++)if(!Q.includes(x)){
   let I=0n,O=0n;
   for(let y=0;y<512;y++)if((y&x)===y)I|=zc[y];else O|=zc[y];
   chart.push([x,I&O,I&~O]);
 }
 const mutable=Q.map((z,i)=>initQ.includes(z)?-1:i).filter(i=>i>=0);
 const dangerous=Q.map((_,j)=>j).sort((j,k)=>pc(syn^inv[j])-pc(syn^inv[k]));
 function floor(v,S,I,x){
  return pc(v)+((v&S)===0n&&((pc(v&I)&1)!==lane[x])?2:0);
 }
 let best=-1,examples=[],tried=0,minDrop=100,ones=0;
 for(const j of mutable){
    const R=[syn,syn^inv[j]];let g=100;
    for(const e of dangerous)if(e!==j)for(const v of R)g=Math.min(g,pc(v),pc(v^inv[e]));
    minDrop=Math.min(minDrop,g);ones+=+(g>=35);
 }
 for(let i=0;i<mutable.length;i++)for(let j=i+1;j<mutable.length;j++){
    const a=mutable[i],b=mutable[j],R=[syn,syn^inv[a],syn^inv[b],syn^inv[a]^inv[b]];
    const noNew=Math.min(...R.map(pc));
    const tests=R.slice();
    for(const e of dangerous)if(e!==a&&e!==b)for(const v of R)tests.push(v^inv[e]);
    tests.sort((x,y)=>pc(x)-pc(y));
    const T=[];for(let i=0;i<tests.length;i++)if(i===0||!T.includes(tests[i]))T.push(tests[i]);
    for(const [x,S,I] of chart){
      let g=noNew;tried++;
      for(const v of T){const w=pc(v);if(w>=g)break;g=Math.min(g,floor(v,S,I,x));if(g<best)break;}
      if(g>best){best=g;examples=[];}
      if(g===best&&examples.length<30)examples.push([Q[a],Q[b],x]);
    }
 }
 return {best,examples,tried,ones,minDrop};
}
return calc(Q);
})();
if(one.best!==33||one.tried!==78318||one.ones!==0)throw Error("one-swap sweep");
const two=(()=>{

function calc(Q){
 const n=Q.length,inv=[],req=[],zc=[];let syn=0n;const bit=Array.from({length:n},(_,i)=>1n<<BigInt(i));
 for(let i=0;i<n;i++){
    let deps=0n;for(let j=0;j<i;j++)if((Q[i]&Q[j])===Q[j])deps|=bit[j];
    req.push(deps);
    if((pc(deps&syn)&1)!==lane[Q[i]])syn|=bit[i];
 }
 for(let j=0;j<n;j++){let c=bit[j];for(let i=j+1;i<n;i++)if(pc(req[i]&c)&1)c|=bit[i];inv.push(c);}
 for(let y=0;y<512;y++){let j=Q.findIndex(x=>(x&y)===y);if(j<0)throw Error("uncovered");zc[y]=bit[j];}
 const chart=[];
 for(let x=0;x<512;x++)if(!Q.includes(x)){
   let I=0n,O=0n;
   for(let y=0;y<512;y++)if((y&x)===y)I|=zc[y];else O|=zc[y];
   chart.push([x,I&O,I&~O]);
 }
 const mutable=Q.map((z,i)=>initQ.includes(z)?-1:i).filter(i=>i>=0);
 const dangerous=Q.map((_,j)=>j).sort((j,k)=>pc(syn^inv[j])-pc(syn^inv[k]));
 function floor(v,S,I,x){
  return pc(v)+((v&S)===0n&&((pc(v&I)&1)!==lane[x])?2:0);
 }


 const tt=Array.from({length:16},(_,a)=>Array.from({length:16},(_,b)=>{let m=0;for(let i=0;i<4;i++)if(a>>i&1)for(let j=0;j<4;j++)if(b>>j&1)m|=1<<(i^j);return m;}));
 const bucket=new Uint8Array(512);for(let y=0;y<512;y++)bucket[y]=Q.findIndex(x=>(x&y)===y);
 const P=new Map();
 function pair(x,y){
   const key=x*512+y;if(P.has(key))return P.get(key);
   const V=new Uint8Array(n);
   for(let u=0;u<512;u++)V[bucket[u]]|=1<<(+( (u&x)===u )+2*(+( (u&y)===u )));
   let D=1;for(const v of V)D|=tt[v][v];
   const z={V,D,tar:1<<(lane[x]+2*lane[y])};P.set(key,z);return z;
 }
 let total=0,triples=0,checked=0,success=[],bestHit=null;
 for(let i=0;i<mutable.length;i++)for(let j=i+1;j<mutable.length;j++)for(let k=j+1;k<mutable.length;k++){
   total++;
   const [a,b,c]=[mutable[i],mutable[j],mutable[k]],R=[0n];for(const q of [a,b,c])R.push(...R.map(v=>v^inv[q]));
   for(let u=0;u<R.length;u++)R[u]^=syn;
   if(R.some(x=>pc(x)<33))continue;
   const E=[];for(const e of dangerous)if(e!==a&&e!==b&&e!==c)E.push(...R.map(v=>v^inv[e]));
   if(E.some(x=>pc(x)<31))continue;
   const good=chart.filter(([x,S,I])=>R.every(v=>floor(v,S,I,x)>=35)&&E.every(v=>pc(v)>=33||(v&S)===0n)).map(v=>v[0]);
   if(good.length<2)continue;
   triples++;
   const tests=[...new Set(E)].map(v=>({w:pc(v),ones:Q.map((z,j)=>v>>BigInt(j)&1n?j:-1).filter(j=>j>=0)})).filter(t=>t.w<35).sort((a,b)=>a.w-b.w);
   for(let i=0;i<good.length;i++)for(let j=i+1;j<good.length;j++){
    const x=good[i],y=good[j],{V,D,tar}=pair(x,y);
    checked++;let ok=true;
    for(const t of tests){
      let v=1;
      for(const j of t.ones){v=tt[v][V[j]];if(v===15)break;}
      if((v&tar)||(t.w<33&&(tt[v][D]&tar))){ok=false;break;}
    }
    if(ok)success.push([Q[a],Q[b],Q[c],x,y]);
   }
 }
 return {total,triples,checked,pairs:P.size,success};
}
return calc(Q);
})();
if(two.checked!==319465||JSON.stringify(two.success)!=="[[121,376,378,90,94]]")throw Error("two-swap sweep");
```

## The next neighborhood: two other protected 53s, but no 52

From the 53-lane witness, every two-out/one-in move retaining the original 35 still fails to reach 52. If either 90 or 94 is removed, the resulting set uses at most two addresses outside the 54-lane scaffold and is already excluded above. Otherwise the two removals must be among the 16 remaining old added lanes. Of their 120 pairs, 64 are ruled out by an old-loss parity case of weight at most 28: three extra bits can repair at most six payments. The remaining 56 pairs and 456 possible new outside addresses give 25,536 candidates. Exact three-bit bucket convolution rejects all of them. For an erasure of a new lane, its syndrome coordinate is unconstrained; for an erasure of an old lane, all three new bits are fixed and the old missing bit is freely completed. This covers the non-meet-closed neighborhood, not all 52-lane layouts.

There are exactly two successful single exchanges of a remaining old added lane for a new outside lane, at the same total size 53: **236→126** and **362→314**. Keeping 90 and 94 fixed, those are the only such exchanges. Exchanging 90 or 94 would move within the earlier two-outside-lane class, where the 53-lane pattern was unique. These extra layouts do not change the 51–53 global bracket.

For replay append this function to the prime/lane definitions above; the three-bit bounded-cost DP only retains syndromes with cost at most four above the old bucket minimum, because larger allowed costs are already accounted for by the three-pair bound.
```js
function nextNeighborhood(oneSwap){

const Q=[8,9,10,40,41,42,56,57,58,72,73,74,76,78,104,105,106,108,120,121,122,168,170,184,185,186,187,232,236,248,249,250,251,252,253,254,255,296,297,312,313,360,361,362,376,378,504,505,506,507,508,509,510,511],n=Q.length,referenceDrop=[121,376,378],newPair=[90,94],mutable=Q.filter(x=>!initQ.includes(x)&&!referenceDrop.includes(x));
const bit=Q.map((v,i)=>1n<<BigInt(i)),dep=Q.map((v,i)=>Q.slice(0,i).reduce((m,w,j)=>(v&w)===w?m|bit[j]:m,0n));
function inv(b){let x=0n;for(let i=0;i<n;i++)if((+(!!(b&bit[i]))^(pc(x&dep[i])&1)))x|=bit[i];return x;}
const full=inv(Q.reduce((m,v,i)=>lane[v]?m|bit[i]:m,0n)),col=new Map(Q.map((x,i)=>[x,inv(bit[i])]));
function family(drop){let F=[full];for(const x of drop)F=F.concat(F.map(v=>v^col.get(x)));return F;}
const bucket=Array.from({length:512},(_,y)=>Q.findIndex(r=>(y&r)===y));
const XOR=Array.from({length:256},()=>new Uint8Array(256));
for(let a=0;a<256;a++)for(let b=0;b<256;b++){
 let x=0;for(let i=0;i<8;i++)if(a>>i&1)for(let j=0;j<8;j++)if(b>>j&1)x|=1<<(i^j);XOR[a][b]=x;
}
function tagTable(x){
 const D=Q.map(()=>{const A=Array(16).fill(Infinity);A[0]=0;return A;});
 for(let y=0;y<512;y++){
  const q=4*+((y&x)===y)+2*+((y&94)===y)+ +((y&90)===y),c=D[bucket[y]],old=c.slice();
  for(let j=0;j<16;j++)c[j^(8+q)]=Math.min(c[j^(8+q)],old[j]+1);
 }
 return D.map(c=>[0,1].map(p=>Array.from({length:3},(_,j)=>{let z=0;for(let v=0;v<8;v++)if(c[8*p+v]<=p+2*j)z|=1<<v;return z;})));
}
const tags=new Map(),stat={settings:0,rejectedBase:0,tested:0,success:[],bestCase:null};
function encode(S){return {w:pc(S),par:Q.map((v,i)=>+(!!(S&bit[i])))};}
function fails(S,table,allow){
 if(S.w>=35)return false;
 const limit=Math.floor((34-S.w)/2);
 if(limit>=3)return true;
 let A=1,B=1,C=1;
 for(let i=0;i<n;i++){
   const [a,b,c]=table[i][S.par[i]];
   if(limit===2)C=XOR[C][a]|XOR[B][b]|XOR[A][c];
   if(limit>=1)B=XOR[B][a]|XOR[A][b];
   A=XOR[A][a];
   if((limit===0?A:limit===1?B:C)===255)return true;
 }
 return (((limit===0?A:limit===1?B:C)&allow)!==0);
}
for(let i=0;i<mutable.length;i++)for(let j=oneSwap?i:i+1;j<(oneSwap?i+1:mutable.length);j++){
 const drop=referenceDrop.concat(oneSwap?[mutable[i]]:[mutable[i],mutable[j]]),R=family(drop),old=Q.filter(x=>!drop.includes(x));
 const tests=[...new Set(old.flatMap(e=>R.map(x=>x^col.get(e))))].map(encode).filter(x=>x.w<35).sort((a,b)=>a.w-b.w);
 if(tests.some(x=>x.w<29)){stat.rejectedBase++;continue;}
 stat.settings++;
 const top=R.map(encode).filter(x=>x.w<35).sort((a,b)=>a.w-b.w);
 for(let x=0;x<512;x++)if(!Q.includes(x)&&!newPair.includes(x)){
   if(!tags.has(x))tags.set(x,tagTable(x));
   const T=tags.get(x), key=lane[90]+2*lane[94]+4*lane[x], full=1<<key;
   const e=Array.from({length:3},(_,i)=>full|(1<<(key^(1<<i))));
   stat.tested++;
   if(tests.some(v=>fails(v,T,full)))continue;
   if(top.some(v=>e.some(a=>fails(v,T,a))))continue;
   stat.success.push([drop,x]);
 }
}
return stat;
}
const at52=nextNeighborhood(false),at53=nextNeighborhood(true);
if(at52.tested!==25536||at52.success.length!==0||
 at53.tested!==5928||JSON.stringify(at53.success)!=='[[[121,376,378,236],126],[[121,376,378,362],314]]')
 throw Error("next neighborhood");
```

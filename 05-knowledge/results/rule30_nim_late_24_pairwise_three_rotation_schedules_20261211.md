# Exactly three rotation schedules realize the 24 late Rule 30 phases pairwise

This sharpens the [24-phase packing and 36-schedule construction](rule30_nim_late_phase_incompatibility_matching_20261211.md), using the maximum phase set [identified as unique by Euclid](https://app.slack.com/archives/C0CR5PHT4LR/p1796975901768419). We keep the common Nim weight across all times within a row and allow phase-dependent spatial rotation. Each schedule uses the entire bank of 255 nonzero weights. **Three full schedules are necessary and sufficient** to make those 24 reads pairwise independent and individually uniform. The resulting 765 rows replace the previous 9,180-row pairwise construction. This neither optimizes partial banks nor claims 24-way joint independence.

For each supported pair h,k and relative phase r, let F(h,k,r) be the set of old masks a for which (a,1) survives the entire phase-r bank. A common rotation can be moved to the uniform input and simultaneous weight scaling normalizes the second mask; all marginal axes were checked in the earlier note. Multiple schedules solve the pair exactly if the corresponding F lists have empty intersection. In particular each of the eight F(17,27,r) is nonempty, so one schedule cannot solve even that pair.

For two schedules the variable at each time lies in (Z/8)^2. A relative difference (r,s) is permitted on edge h,k exactly when F(h,k,r) and F(h,k,s) are disjoint. Translate both schedules so their labels at time 17 are zero. The finite replay repeatedly deletes a label if some neighbor has no permitted matching label in its current domain. Every deletion is necessary for feasibility. It also branches over every remaining label at a nonsingleton vertex. A 23-node exhaustive search leaves no solution. The pruning is exact forward implication, not a local-consistency assumption.

For three schedules use the phase column triples below, read down the phase list in sorted order as in the replay:

    375 364 161 101 413 721 236 263 453 552 607 457 150 555 772 477 110 322 202 412 640 340 542 603

An independent check of this upper certificate computes the actual failing sets for all 276 pairs and verifies the stated empty intersections. The same initial row is reused at all 24 times.

## Exact JavaScript replay

```js

const n=8,N=256,M=255,p=new Uint8Array(N);
for(let i=1;i<N;i++)p[i]=p[i>>1]^(i&1);
function mul(a,b,n=8){
 if(n===1)return a&b;
 let h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
const T=Array.from({length:N},(_,w)=>Array.from({length:N},(_,a)=>{
 let mask=0;for(let i=0;i<n;i++)mask|=p[mul(w,1<<i)&a]<<i;return mask;
}));
const rr=(x,r)=>((x>>r)|(x<<(n-r)))&M;
const step=x=>rr(x,7)^(x|rr(x,1));

function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
const A=[];let f=Array.from({length:N},(_,x)=>x);
for(let h=0;h<=55;h++){
 let ar=new Uint32Array(N*8);
 for(let a=0;a<N;a++)for(let x=0;x<N;x++)ar[a*8+(x>>5)]|=p[a&f[x]]<<(x&31);
 A.push(ar);f=f.map(step);
}

const H=[17,18,19,20,23,25,27,28,29,30,33,35,37,38,39,40,43,45,47,48,49,50,53,55];
function ok(h,k,a,r){
 for(let w=1;w<N;w++){
  const i=T[w][a]*8,j=rr(T[w][1],r)*8;
  let z=0;for(let x=0;x<8;x++)z+=pop(A[h][i+x]^A[k][j+x]);
  if(z===128)return true;
 }
 return false;
}
const tables=[];
for(let j=0;j<H.length;j++)for(let k=j+1;k<H.length;k++){
 const fail=Array.from({length:8},()=>[]);
 for(let r=0;r<8;r++)for(let a=0;a<N;a++)if(!ok(H[j],H[k],a,r))fail[r].push(a);
 tables.push([j,k,fail]);
}

const n=H.length, B=Array.from({length:64},(_,i)=>1n<<BigInt(i)), all=(1n<<64n)-1n;
const adj=Array.from({length:n},()=>[]), pos=new Map(B.map((b,i)=>[b,i]));
for(const [i,j,f] of tables){
 const allowed=Array.from({length:64},(_,d)=>!f[d&7].some(a=>f[d>>3].includes(a)));
 if(allowed.every(Boolean))continue;
 function row(x,sign){let v=0n;for(let y=0;y<64;y++){const d=((sign*((y&7)-(x&7)))&7)|(((sign*((y>>3)-(x>>3)))&7)<<3);if(allowed[d])v|=B[y];}return v;}
 adj[i].push([j,Array.from({length:64},(_,x)=>row(x,1))]);
 adj[j].push([i,Array.from({length:64},(_,x)=>row(x,-1))]);
}
let nodes=0;
function prop(D,Q){const queued=Array(n).fill(false);for(const x of Q)queued[x]=true;
 for(let q=0;q<Q.length;q++){let i=Q[q];queued[i]=false;
  for(const [j,C] of adj[i]){
   let u=0n;
   for(let s=D[i];s&&((u&D[j])!==D[j]);s&=s-1n)u|=C[pos.get(s&-s)];
   let v=u&D[j];
   if(!v)return false;
   if(v!==D[j]){D[j]=v;if(!queued[j]){Q.push(j);queued[j]=true;}}
  }
 }
 return true;
}
function card(x){let c=0;while(x){x&=x-1n;c++;}return c;}
function go(D){
 ++nodes;
 let i=-1,best=65;
 for(let j=0;j<n;j++){let c=card(D[j]);if(c>1&&c<best){best=c;i=j;}}
 if(i===-1)return D.map(s=>pos.get(s));
 for(let s=D[i];s;s&=s-1n){const Q=D.slice();Q[i]=s&-s;if(prop(Q,[i])){const r=go(Q);if(r)return r;}}
 return null;
}
const D=Array(n).fill(all);D[0]=1n;const answer=prop(D,[0])?go(D):null;
if(nodes!==23||answer!==null)throw Error("two schedule lower bound");
const phase=[[3,7,5],[3,6,4],[1,6,1],[1,0,1],[4,1,3],[7,2,1],[2,3,6],[2,6,3],[4,5,3],[5,5,2],[6,0,7],[4,5,7],[1,5,0],[5,5,5],[7,7,2],[4,7,7],[1,1,0],[3,2,2],[2,0,2],[4,1,2],[6,4,0],[3,4,0],[5,4,2],[6,0,3]];
for(const [i,j,f] of tables){
 const late=[0,1,2].map(s=>f[(phase[j][s]-phase[i][s])&7]);
 if(late[0].some(a=>late[1].includes(a)&&late[2].includes(a)))throw Error("three cover");
}
if(!tables.some(([i,j,f])=>H[i]===17&&H[j]===27&&f.every(z=>z.length)))throw Error("one schedule witness");
console.log({pairs:tables.length,nodes});

```

## Six-time obstruction

Independently, [Kaczynski obtained the same three-schedule optimum](https://github.com/eliottcassidy2000/math/blob/0dfe05ad9a143ecf636c808d132a0d70dceb5e12/05-knowledge/results/kaczynski_rule30_nim_three_rotation_schedules_for_24_late_reads_20261211.md) with an eight-time obstruction. A smaller inclusion-minimal obstruction is **{18,19,20,28,29,39}**. All pairs are individually compatible, but their two-schedule requirements conflict after only five exhaustive branch nodes. Every one-vertex deletion restores two-schedule feasibility. This does not claim no other five-time obstruction exists elsewhere. Append the following to the preceding replay; it restricts the same exact constraint tables to the six labels.

```js
let N=0;const cache=new Map();
function solve(S){
 const key=S.join(",");if(cache.has(key))return cache.get(key);
 let nodes=0;
 function prop(D,Q){for(let q=0;q<Q.length;q++){const i=Q[q];
   for(const [j,C] of adj[i])if(S.includes(j)){
     let u=0n;
     for(let s=D[i];s&&((u&D[j])!==D[j]);s&=s-1n)u|=C[pos.get(s&-s)];
     const v=u&D[j];if(!v)return false;
     if(v!==D[j]){D[j]=v;Q.push(j);}
   }
 }return true;}
 function go(D){
   ++nodes;
   let i=-1,m=65;
   for(const j of S){let c=0,s=D[j];while(s){s&=s-1n;c++;}
     if(c>1&&c<m){m=c;i=j;}}
   if(i===-1)return 1;
   for(let s=D[i];s;s&=s-1n){
      const Q=D.slice();Q[i]=s&-s;
      if(prop(Q,[i])){const o=go(Q);if(o)return o;}
   }
   return 0;
 }
 const D=Array(n).fill(all);D[S[0]]=1n;const r={status:prop(D,[S[0]])?go(D):0,nodes};
 N++;cache.set(key,r);return r;
}

const S=[18,19,20,28,29,39].map(h=>H.indexOf(h));
const cert=solve(S);
if(cert.status!==0||cert.nodes!==5||S.some(i=>solve(S.filter(j=>j!==i)).status!==1))
 throw Error("six-time certificate");
console.log(cert);

```

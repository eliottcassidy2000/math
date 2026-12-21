# All 2,359 old ports at the peak Gilbreath cut are individually essential

In the [2,909-wheel replay](https://github.com/eliottcassidy2000/math/blob/88e8713d75e6bdc35cc52cc457f699cb9d5130c3/research/gilbreath-two-anchor-wheel-2909-narrower-windows.md), take ranks 967754..968226, row 19 after structural reduction to stability, cut after 437 of the 453 letters. For every one of the 2,359 current vertices i there is an accepted word whose prefix and suffix masks intersect in **exactly {i}**. Thus even deleting one old state, without changing any other transitions, changes the accepted language. This is a sharp deletion-only lower bound for that representation, not a lower bound of 2,359 for arbitrary new graphs. [Gauss's 2,215 incompatible pairs](https://github.com/eliottcassidy2000/math/blob/7d20552ce810f111aed4adcae6f3c2de9388c691/research/gauss-gilbreath-peak-cut-state-addressed-fooling-set.md) lower-bound arbitrary replacement instead.

## Exact witnesses

Over the 16-letter suffix, reverse subset propagation has successive distinct mask counts
```
2,2,2,3,10,34,76,126,209,309,526,802,1141,1688,2180,2375.
```
To get the left masks, start **at each named cut state**, generate six predecessor paths per state, and reread each path label word from the root, retaining all states reached by it. This gives 2,401 distinct prefix masks. Index the exact suffix masks by their contained ports. For each prefix mask P and i in P, test those indexed suffix masks Q for P∩Q={i}. Every port has a witness. Sampling is only a way to find prefix words; the union-of-transitions mask check is exact, and the universal conclusion over ports is justified because no port is left unwitnessed. A separate 1,900-attempt root-biased sample found only 36 forced ports when using both halves from those sampled whole words. Rare ports cannot safely be treated as redundant.

## Smaller cut: deleting and merging can complement each other

The exact rule for the combined operation is: take mutually disjoint nonempty safe classes, allowing some ports to be omitted, and cover every originally accepted pair with a class meeting both of its masks. Safety still uses the *original* missing pairs: the same conflict graph as [Shannon's quotient](https://github.com/eliottcassidy2000/math/blob/bc1b31812d0eb4918cd85ba0a552a70a8e12c914/research/shannon-gilbreath-conflict-graph-exact-semantic-cut-quotient.md). A removed state cannot authorize a new accepted pair.

For a four-port synthetic seam, use prefix masks [8,15,5] and suffix masks [6,11,10,13], little endian. One side forces singleton states 3, 2 and 0 in three different old intersections; these three suffice, so deletion alone costs three. The conflict graph is K4 minus (0,2), hence merging alone also costs three. Delete 1 and merge 0 with 2: the surviving masks of classes are [5,8] and preserve every pair (there are ten accepted representative pairs). Two is optimal because the matrix is not a rectangle. This gadget is realizable by positive triples: assign distinct labels u and v to the named prefix and suffix types, and at common port i use (10+i−u,10+i,10+i+v). Folding once outputs (u,v). Taking disjoint copies at one seam, using globally distinct output labels, gives a 3t-versus-2t gap.

For comparison, on Shannon's actual row-eight 14-port wheel seam at 776446..776457, the original masks give thirteen mandatory singleton ports (0 through 12), and 13 is sufficient before merging. Deleting then merging still needs 11, equal to merging alone on this fixture; arbitrary replacement has the independently documented width 9. The 52 accepted profile pairs are the quotient on equal masks; the source counts 54 distinct full words. This small-seam comparison does not change either wheel cutoff.

## Replay

```js
const replay = (cut,N=1048576,H=256,limit=200000)=>{
const M=16290089, s=new Uint16Array(M+1); for(let p=2;p*p<=M;p++)if(!s[p])for(let j=p*p;j<=M;j+=p)if(!s[j])s[j]=p;
let P=[];for(let j=3;j<=M;j+=2)if(!s[j])P.push(j);
let C=[];for(let j=3;j<=P[N];j+=2)if(!s[j]||s[j]>cut)C.push(j);
let E=[0],L=Array(N+1);L[N]=C.length-1;for(let i=1;i<=N;i++){let j=E[i-1]+1;while((C[j]^P[i])&2)j++;E.push(j)}for(let i=N-1;i>=0;i--){let j=L[i+1]-1;while((C[j]^P[i])&2)j--;L[i]=j}
let ref=Int16Array.from(E.slice(1),(x,i)=>(C[x]-C[E[i]])/2);
let a=Int32Array.from(P.slice(1,N+1),(v,i)=>(v-P[i])/2); const Z={N,pr:P,C,E,L,first:E.findIndex((x,i)=>x!==L[i])}; 

function setup(P,a){let N=a.length,pr=new Int32Array(N+1);pr[0]=3;for(let i=0;i<N;i++)pr[i+1]=pr[i]+2*a[i];let M=pr[N],s=new Uint16Array(M+1);for(let q=3;q*q<=M;q+=2)if(!s[q])for(let j=q*q;j<=M;j+=2*q)if(!s[j])s[j]=q;let C=[];for(let j=3;j<=M;j+=2)if(!s[j]||s[j]>P)C.push(j);let E=new Int32Array(N+1),L=new Int32Array(N+1);E[0]=0;L[N]=C.length-1;for(let i=1;i<N;i++){let j=E[i-1]+1;while((C[j]^pr[i])&2)j++;E[i]=j}E[N]=C.length-1;for(let i=N-1;i>0;i--){let j=L[i+1]-1;while((C[j]^pr[i])&2)j--;L[i]=j}L[0]=0;let first=0;while(first<N&&E[first]===L[first])first++;return {N,pr,C,E,L,first}}
function make(z,start,end,rev=false){
 let {C,E,L,pr}=z,G=[[[]]],ids=new Map([[E[rev?end:start],0]]);
 for(let k=0;k<end-start;k++){let i=rev?end-k-1:start+k+1,lev=G.at(-1),next=[],to=new Map();for(let [j,id] of ids){let l=rev?E[i]:Math.max(j+1,E[i]),h=rev?Math.min(j-1,L[i]):L[i];for(let y=l;y<=h;y++)if(!((C[y]^pr[i])&2)){if(!to.has(y)){to.set(y,next.length);next.push([])}lev[id].push([Math.abs(C[y]-C[j])/2,to.get(y)])}}ids=to;G.push(next)}return G
}
function suffix(G){let n=G.length,ids=G[n-1].map(()=>0),out=Array(n);out[n-1]=[[]];for(let i=n-2;i>=0;i--){let at=new Map(),rows=[],newIds=[];for(let row of G[i]){let z=row.map(([v,j])=>[v,ids[j]]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);let uniq=[],key="";for(let [v,j] of z){let p=v+","+j;if(uniq.length&&p===key.slice(key.lastIndexOf(";")+1))continue;uniq.push([v,j]);key+=(key?";":"")+p}let k=at.get(key);if(k===undefined){k=rows.length;at.set(key,k);rows.push(uniq)}newIds.push(k)}out[i]=rows;ids=newIds}return out}
function reverse(G){let out=G.map(a=>a.map(()=>[])).reverse(),n=G.length;for(let i=0;i<n-1;i++)for(let j=0;j<G[i].length;j++)for(let [v,k] of G[i][j])out[n-2-i][k].push([v,j]);return out}
function count(G){let nodes=0,width=0,edges=0;for(let a of G){nodes+=a.length;width=Math.max(width,a.length);for(let r of a)edges+=r.length}return {nodes,width,edges}}
function reduce(G,mode){G=suffix(G);if(mode===0)return G;while(true){let n=count(G).nodes;G=reverse(suffix(reverse(G)));G=suffix(G);if(count(G).nodes===n)return G;if(mode===1)return G}}
function foldNFA(G,lim){let H=[[[]]],states=[],at=new Map();
 function intern(b,j,at,states,rows){let key=b+","+j,id=at.get(key);if(id===undefined){id=states.length;at.set(key,id);states.push([b,j]);rows.push([])}return id}
 let lev=H[0][0],root=G[0][0],newrows=[];for(let [a,i] of root)for(let [b,j] of G[1][i])lev.push([Math.abs(a-b),intern(b,j,at,states,newrows)]);H.push(newrows);
 for(let k=2;k<G.length-1;k++){let rows=H.at(-1),next=[],to=new Map(),nr=[];for(let i=0;i<states.length;i++){let [a,j]=states[i];for(let [b,r] of G[k][j])rows[i].push([Math.abs(a-b),intern(b,r,to,next,nr)])}if(next.length>lim)return null;states=next;H.push(nr)}
 return H
}
function singleton(G){for(let i=0;i<G.length-1;i++){let label=-1;for(let row of G[i])for(let [v,j] of row){if(label<0)label=v;else if(label!==v)return false}}return true}
function run(z,start,end,T,lim=20000,mode=1,rev=false){let G=reduce(make(z,start,end,rev),mode),peak={nodes:0,width:0,edges:0},hist=[];for(let t=0;t<=T;t++){let q=count(G);for(let k in peak)peak[k]=Math.max(peak[k],q[k]);if(t%25===0)hist.push([t,q.width,q.nodes]);if(singleton(G))return {t,...peak,hist};if(t===T)break;G=foldNFA(G,lim);if(!G)return {t:-1,stopped:t,...peak,hist};G=reduce(G,mode)}return {t:-1,...peak,hist}}




function masks(G, cap){
 const res=Array(G.length);let cur=new Map([["0",[0]]]);res[0]=[...cur.values()];
 for(let k=0;k<G.length-1;k++){
  const nxt=new Map();let overflow=false;
  for(const S of cur.values()){
   const B=new Map();
   for(const i of S)for(const [l,j] of G[k][i]){if(!B.has(l))B.set(l,new Set());B.get(l).add(j)}
   for(const ns of B.values()){const xs=[...ns].sort((a,b)=>a-b),key=xs.join(",");nxt.set(key,xs);if(nxt.size>cap){overflow=true;break}}
   if(overflow)break;
  }
  if(overflow)break;cur=nxt;res[k+1]=[...cur.values()];
 }
 return res;
}
function check(G,cap){
 let f=G.findIndex(level=>new Set(level.flatMap(es=>es.map(e=>e[0]))).size>1),l=G.findLastIndex(level=>new Set(level.flatMap(es=>es.map(e=>e[0]))).size>1);
 let X=masks(G,cap),Y=masks(reverse(G),cap).reverse(),h=[],g=[],miss=0;
 for(let k=f+1;k<=l;k++){
  if(G[k].length===1){g.push(k);continue}
  if(!X[k]||!Y[k]){miss++;continue}
  let p=X[k].map(xs=>xs.reduce((b,i)=>b|(1n<<BigInt(i)),0n)),q=Y[k].map(xs=>xs.reduce((b,i)=>b|(1n<<BigInt(i)),0n));
  if(p.every(x=>q.every(y=>x&y)))h.push([k,G[k].length,p.length,q.length]);
 }
 return {h,g,miss};
}

let seed=41791;function rnd(n){seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>5)%n;}
function word(G){let i=0;return G.slice(0,-1).map(L=>{let [a,j]=L[i][rnd(L[i].length)];i=j;return a});}
function pathMasks(G,w){let s=new Set([0]);let out=[1n];for(let k=0;k<w.length;k++){const a=w[k];let next=new Set();for(const i of s)for(const [b,j] of G[k][i])if(a===b)next.add(j);s=next;out.push([...s].reduce((r,i)=>r|(1n<<BigInt(i)),0n));}return out;}
function fast(G,n){
 let f=G.findIndex(level=>new Set(level.flatMap(es=>es.map(e=>e[0]))).size>1),l=G.findLastIndex(level=>new Set(level.flatMap(es=>es.map(e=>e[0]))).size>1);
 let cand=Array.from({length:Math.max(0,l-f)},(_,i)=>f+1+i),all=cand.length;
 if(!all)return [0,0,0];
 const R=reverse(G),X=[],Y=[];
 for(let i=0;i<n&&cand.length;i++){const u=word(G),v=word(G),A=pathMasks(G,u),B=pathMasks(R,v.reverse()).reverse();X.push(A);Y.push(B);
  cand=cand.filter(k=>X.every(a=>a[k]&B[k])&&Y.every(b=>A[k]&b[k]));
 }
 return [all,all-cand.length,cand.length];
}

let G=reduce(make(Z,967754,968226),2);
for(let t=0;t<19;t++) G=reduce(foldNFA(G,60000),2);
const k=G.findIndex(x=>x.length===2359),RG=reverse(G); if(k!==437)throw Error(k);
function pathAt(G,w,len){let s=new Set([0]);for(let k=0;k<len;k++){let next=new Set();for(const i of s)for(const [b,j] of G[k][i])if(w[k]===b)next.add(j);s=next;}return [...s].reduce((r,i)=>r|(1n<<BigInt(i)),0n);}
let U=[1n],hist=[];
for(let z=0;z<G.length-1-k;z++){const V=new Set();
for(let p of U){const L=new Map();while(p){const q=p&-p,i=q.toString(2).length-1;p^=q;for(const [a,b] of RG[z][i])L.set(a,(L.get(a)||0n)|(1n<<BigInt(b)));}
for(const m of L.values())V.add(m);}
U=[...V];hist.push(U.length);if(U.length>100000)break;}
function addr(X,j,i){const w=[];for(;i<X.length-1;i++){const e=X[i][j],t=e[rnd(e.length)];w.push(t[0]);j=t[1];}return w;}
let PX=new Set();let found=new Set(),n=G[k].length;
for(let trial=0;trial<6;trial++)for(let j=0;j<n;j++){const w=addr(RG,j,G.length-1-k).reverse();PX.add(pathAt(G,w,k));}
let by=Array.from({length:n},()=>[]);
for(const u of U)for(let b=u;b;){const z=b&-b;b^=z;by[z.toString(2).length-1].push(u);}
for(const p of PX)for(let b=p;b;){const u=b&-b;b^=u;const j=u.toString(2).length-1;if(!found.has(j)&&by[j].some(q=>(p&q)===u))found.add(j);}
return {k,n,prefixMasks:PX.size,suffixMasks:U.length,mandatory:found.size,notFound:[...Array(n).keys()].filter(j=>!found.has(j))};
};console.log(replay(2909));
console.log((()=>{
let seed=12861, rnd=n=>{seed=(Math.imul(1664525,seed)+1013904223)>>>0;return (seed>>>5)%n;};const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
function f(A,B,w){
 const full=(1<<w)-1,pairs=A.flatMap(a=>B.map(b=>[a,b]));let target=0n, E=Array(w).fill(0);
 pairs.forEach(([a,b],j)=>{if(a&b)target|=1n<<BigInt(j);else for(let i=0;i<w;i++)if(a>>i&1)E[i]|=b;else if(b>>i&1)E[i]|=a;});
 const masks=[];const covers=[0n];
 for(let q=1;q<=full;q++){
 let cover=0n;let ok=true;for(let i=0;i<w;i++)if((q>>i&1)&&(E[i]&q)){ok=false;break;}
 if(!ok)continue;
 pairs.forEach(([a,b],j)=>{if((a&q)&&(b&q))cover|=1n<<BigInt(j);});
 masks.push(q);covers[q]=cover;}
 let d=Infinity,n=Infinity,k=Infinity,best=[];
 const rec=(remaining,v,y)=>{
   if(y===target&&v.length<k){k=v.length;best=v.slice();}
   if(!remaining){n=Math.min(n,v.length);return;}
   let u=remaining&-remaining;
   for(let q of masks)if((u&q)&&(q&remaining)===q)rec(remaining^q,[...v,q],y|covers[q]);
 };
 rec(full,[],0n);
 for(let q=1;q<=full;q++){let t=0n;for(let i=0;i<w;i++)if(q>>i&1)t|=covers[1<<i];if(t===target)d=Math.min(d,pop(q));}
 // Joint: allow skipping unused vertices during partition.
 function rr(remaining,v,y){
   if(y===target){if(v.length<=k){k=v.length;best=v.slice();}return;}
   if(!remaining||v.length>=k)return;
   let u=remaining&-remaining;rr(remaining^u,v,y);
   for(let q of masks)if((u&q)&&(q&remaining)===q)rr(remaining^q,[...v,q],y|covers[q]);
 }
 rr(full,[],0n);return {d,n,k,best,E,profileAccepted:popBig(target)};
}
function popBig(x){let c=0;for(;x;x&=x-1n)c++;return c;}
const A=[8309,10519,2583,515,11,3959,2064,128,5124,1,8,20,2049],B=[1537,1026,4300,8216,608,8608,288,1088,6144];
let synthetic=null; for(let t=0;t<100000;t++){
 const w=4,gen=()=>[...new Set(Array.from({length:4},()=>1+rnd(15)))];const a=gen(),b=gen();
 if(a.reduce((x,y)=>x|y)!==15||b.reduce((x,y)=>x|y)!==15)continue;
 const z=f(a,b,w);if(z.k<z.n&&z.k<z.d){synthetic={a,b,...z};break;}
}
return {synthetic,real:f(A,B,14)};
})())
```

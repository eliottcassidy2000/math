
function witness62(){
 const pair=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pair.push([i,j]);
 function has(u,v){
  if(v<12)return u<6&&v>=6&&u!==v-6;
  if(u<12)return pair[v-12].includes(u%6);
  return pair[u-12].every(x=>!pair[v-12].includes(x));
 }
 const big=new Set([0,1,2,3,6,7,10,11]);let k=0;
 const fibers=Array.from({length:27},(_,v)=>Array.from({length:big.has(v)?3:2},()=>k++));
 const A=Array.from({length:k},()=>new Uint8Array(k));
 for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)for(let z=j+1;z<27;z++)if(has(i,j)&&has(i,z)&&has(j,z)){
  const F=[i,j,z].map(v=>fibers[v]).sort((a,b)=>b.length-a.length);
  for(let p=0;p<3;p++)for(let q=p+1;q<3;q++)for(let a=0;a<F[p].length;a++)for(let b=0;b<F[q].length;b++){
   if(a===b&&p===0&&F[0].length===3&&(q===1||F[2].length===3))continue;
   A[F[p][a]][F[q][b]]=A[F[q][b]][F[p][a]]=1;
  }
 }
 let pages=[0,0,0];
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)if(A[i][j]){
  let p=0;for(let v=0;v<k;v++)p+=A[i][v]&A[j][v];
  if(p<1||p>2)throw Error("invalid page count");pages[p]++;
 }
 if(k!==62||pages[1]!==48||pages[2]!==600)throw Error("wrong graph");
 return A;
}

function blockers(A,K){
const n=A.length, ee=[], eid=Array.from({length:n},()=>new Int16Array(n).fill(-1)),words=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j]){eid[i][j]=eid[j][i]=ee.length;ee.push([i,j]);}
const E=ee.length,S=new Set(),base=[];
const has=(u,v)=>A[u][v]&&!S.has(eid[u][v]);
for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)if(!A[u][v]){
 let d=0;for(let w=0;w<n;w++)d+=A[u][w]&A[v][w];if(d<=2+K)base.push([u,v]);
}
function bad(u,v){
 const T=[];for(let w=0;w<n;w++)if(has(u,w)&&has(v,w))T.push(w);
 if(T.length>2)return T.slice(0,3).flatMap(w=>[eid[u][w],eid[v][w]]);
 for(const w of T)for(const x of [u,v]){
  const P=[];for(let y=0;y<n;y++)if(has(x,y)&&has(w,y))P.push(y);
  if(P.length>1)return [eid[u][w],eid[v][w],...P.slice(0,2).flatMap(y=>[eid[x][y],eid[w][y]])];
 }
 return null;
}
for(const [u,v] of base){
 const found=[],seen=new Set();
 function rec(){
   const dx=[...S].sort((a,b)=>a-b),key=dx.join(",");
   if(seen.has(key)||found.some(x=>x.every(i=>S.has(i))))return;
   seen.add(key);const f=bad(u,v);
   if(!f){found.push(dx);return}
   if(S.size===K)return;
   for(const i of new Set(f)){if(i<0||S.has(i))throw Error("bad blocker");S.add(i);rec();S.delete(i);}
 }
 rec();
 const minimal=found.filter(x=>!found.some(y=>y.length<x.length&&y.every(i=>x.includes(i))));
 words.push(minimal)
}
return{ee,base,words};
}

function connected(R,K){
 const E=R.ee.length, ix=Array.from({length:E},()=>[]), docs=new Map(), Q=Array.from({length:K+1},()=>new Map());
 function key(S){let h=0;for(const i of S)h=h*1024+i+1;return h;}
 for(let i=0;i<R.words.length;i++)for(const w of R.words[i]){
  const h=key(w);if(!docs.has(h)){docs.set(h,{w,ids:[]});for(const e of w)ix[e].push(w);Q[w.length].set(h,w);}
  docs.get(h).ids.push(i);
 }
 const hist=[], bad=[];
 for(let j=1;j<=K;j++){
  const counts={};for(const S of Q[j].values()){
   const active=new Set();for(let m=1;m<1<<j;m++){let h=0;for(let i=0;i<j;i++)if(m>>i&1)h=h*1024+S[i]+1;
    for(const i of docs.get(h)?.ids??[])active.add(i);
   }
   counts[active.size]=(counts[active.size]??0)+1;
   if(active.size>=j)bad.push([S,[...active]]);
   if(j===K)continue;
   for(const e of S)for(const w of ix[e]){
    const z=[...new Set([...S,...w])].sort((a,b)=>a-b);
    if(z.length>j&&z.length<=K)Q[z.length].set(key(z),z);
   }
  } hist.push(counts);
 }
 return {hist,bad};
}
const R=blockers(witness62(),5), z=connected(R,5);
const expect=[{1:48},{1:420,2:150},{1:2472,2:1392,3:28},{1:7472,2:15128,3:1772},{1:13776,2:58184,3:29284,4:136,5:32}];
if(R.base.length!==186||JSON.stringify(z.hist)!==JSON.stringify(expect))throw Error("connected histogram");
const ties=z.bad.filter(([S])=>S.length===5);
if(ties.length!==32)throw Error("ties");
for(const [S,I] of ties){
 const A=witness62();for(const i of S){const [u,v]=R.ee[i];A[u][v]=A[v][u]=0;}
 for(const i of I){const [u,v]=R.base[i];A[u][v]=A[v][u]=1;}
 let ok=true;
 for(let u=0;u<A.length;u++)for(let v=u+1;v<A.length;v++)if(A[u][v]){
  let d=0;for(let w=0;w<A.length;w++)d+=A[u][w]&A[v][w];if(d<1||d>2)ok=false;
 }
 if(ok)throw Error("connected tie unexpectedly legal");
}
console.log(z.hist);

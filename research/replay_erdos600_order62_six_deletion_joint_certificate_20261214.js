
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
 const n=A.length,ee=[],eid=Array.from({length:n},()=>new Int16Array(n).fill(-1)),words=[],base=[],v0=new Int32Array(n),v1=new Int32Array(n);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(A[i][j]){
  eid[i][j]=eid[j][i]=ee.length;ee.push([i,j]);
  (j<32?v0:v1)[i]|=1<<(j%32);(i<32?v0:v1)[j]|=1<<(i%32);
 }
 function flip(e){let [i,j]=ee[e];(j<32?v0:v1)[i]^=1<<(j%32);(i<32?v0:v1)[j]^=1<<(i%32);}
 function common(i,j,lim){let out=[],l=v0[i]&v0[j],h=v1[i]&v1[j];while(l&&out.length<lim){let p=l&-l;out.push(31-Math.clz32(p));l^=p;}while(h&&out.length<lim){let p=h&-h;out.push(63-Math.clz32(p));h^=p;}return out;}
 function bad(u,v){
  const T=common(u,v,3);if(T.length===3)return T.flatMap(w=>[eid[u][w],eid[v][w]]);
  for(const w of T)for(const x of [u,v]){const P=common(x,w,2);if(P.length===2)return [eid[u][w],eid[v][w],...P.flatMap(y=>[eid[x][y],eid[w][y]])];}return null;
 }
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)if(!A[u][v]&&common(u,v,K+3).length<=K+2){
  base.push([u,v]);const S=[],seen=new Set(),minimal=[];
  function rec(){
   const DX=[...S].sort((a,b)=>a-b),key=String.fromCharCode(...DX);if(seen.has(key))return;seen.add(key);
   const f=bad(u,v);
   if(!f){for(const i of S){flip(i);const need=bad(u,v);flip(i);if(!need)return;}minimal.push(DX);return;}
   if(S.length===K)return;
   for(const i of new Set(f)){if(i<0||S.includes(i))throw Error("bad");flip(i);S.push(i);rec();S.pop();flip(i);}
  }
  rec(); words.push(minimal);
 }
 return {ee,base,words};
}
function connected(R,K){
 const ix=Array.from({length:R.ee.length},()=>[]),docs=new Map(),one=new Map(),two=new Map(),Q=Array.from({length:K+1},()=>new Map());
 const key=S=>String.fromCharCode(...S);
 for(let i=0;i<R.words.length;i++)for(const w of R.words[i]){
  const h=key(w);
  if(!docs.has(h)){
   docs.set(h,[i]);for(const e of w)ix[e].push(w);Q[w.length].set(h,w);
   if(w.length>=2)for(let a=0;a<w.length;a++){
    let k=key(w.filter(x=>x!==w[a]));if(!one.has(k))one.set(k,[]);one.get(k).push(w[a]);
    if(w.length>=3)for(let b=a+1;b<w.length;b++){let k=key(w.filter(x=>x!==w[a]&&x!==w[b]));if(!two.has(k))two.set(k,[]);two.get(k).push([w[a],w[b]]);}
   }
  }else docs.get(h).push(i);
 }
 const hist=[],bad=[];
 function emit(S,C){const d=[...S,...C].sort((a,b)=>a-b);Q[d.length].set(key(d),d);}
 for(let j=1;j<=K;j++){
  const counts={};for(const S of Q[j].values()){
   const active=new Set();
   for(let m=1;m<(1<<j);m++){
    let h='';for(let i=0;i<j;i++)if(m>>i&1)h+=String.fromCharCode(S[i]);
    for(const i of docs.get(h)??[])active.add(i);
    if(j===K-1||j===K-2)for(const e of one.get(h)??[])if(!S.includes(e))emit(S,[e]);
    if(j===K-2)for(const [e,f] of two.get(h)??[])if(!S.includes(e)&&!S.includes(f))emit(S,[e,f]);
   }
   counts[active.size]=(counts[active.size]??0)+1;
   if(active.size>=j)bad.push([S,[...active]]);
   if(j>=K-2)continue;
   for(const e of S)for(const w of ix[e]){
    const z=[...new Set([...S,...w])].sort((a,b)=>a-b);
    if(z.length>j&&z.length<=K)Q[z.length].set(key(z),z);
   }
  } hist.push(counts);
 }
 return {hist,bad};
}

const R=blockers(witness62(),6), z=connected(R,6);
const row=[107176,185516,198740,23064,4776,400,48];
if(R.base.length!==242||R.words.reduce((s,w)=>s+w.length,0)!==113120
 ||String(Object.values(z.hist[5]))!==String(row)||z.bad.some(([a,b])=>b.length>a.length&&(a.length!==6||b.length!==7)))throw Error("histogram");
function defects(S,I){
 const A=witness62();
 for(const i of S){const [u,v]=R.ee[i];A[u][v]=A[v][u]=0;}
 for(const i of I){const [u,v]=R.base[i];A[u][v]=A[v][u]=1;}
 let under=0,over=0;
 for(let u=0;u<A.length;u++)for(let v=u+1;v<A.length;v++)if(A[u][v]){
  let d=0;for(let w=0;w<A.length;w++)d+=A[u][w]&A[v][w];
  if(d<1)under++;if(d>2)over++;
 }
 return [under,over];
}
let gains=0,ties=0,with7=0,with6=0,overHist={};
for(const [S,I] of z.bad)if(S.length===6){
 if(I.length===7){with7++;const [u,o]=defects(S,I);if(!u&&!o)gains++;overHist[o]=(overHist[o]??0)+1;}
 else if(I.length===6)with6++;
 for(const J of I.length===7?I.map((_,i)=>I.filter((_,j)=>i!==j)):[I])if(defects(S,J).every(x=>x===0))ties++;
}
if(with7!==48||with6!==400||gains||ties||JSON.stringify(overHist)!==JSON.stringify({11:8,12:32,13:8}))throw Error("joint certificate");
console.log({hist:z.hist,with6,with7,gains,ties,overHist});

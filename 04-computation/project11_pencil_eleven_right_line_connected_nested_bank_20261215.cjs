'use strict';
const P=[[3,4,8,26],[7,10,19,20],[1,16,22],[1,6,7,26],[3,6,8,23],[8,10,21],[5,10,13,26],[1,6,18,23],[7,9,15,17],[8,13,16,20],[9,12,15],[19,23,24],[0,13,18,24],[5,12,22],[0,12,24],[4,17,18],[2,5,11,22],[4,13,17,21],[0,11,19],[2,14,16,18],[20,21,25],[9,12,15],[2,5,14,24],[6,17,25],[2,3,4,11],[3,14,22],[0,11,23,25]];

const N=27,full=(1<<N)-1, M=Array.from({length:N},(_,j)=>P.reduce((s,r,i)=>s|(r.includes(j)?1<<i:0),0));
const pcount=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const idx=x=>31-Math.clz32(x&-x);
let ncover=0,tried=0,calls=0;
function ham(R){
 const A=P.map((S,i)=>R.reduce((a,j)=>a|(S.includes(j)?M[j]:0),0)&~(1<<i));
 if(A.some(x=>pcount(x)<2))return null;
 tried++;let budget=40000;
 const root=A.reduce((j,x,i)=>pcount(A[j])>pcount(x)?i:j,0), dead=new Set;
 function path(v,z,q){
  if(!z)return A[v]&(1<<root)?q:null;
  calls++;
  const key=z*32+v;if(dead.has(key))return null;
  const endMask=z|(1<<v)|(1<<root);
  for(let T=z;T;T&=T-1)if(pcount(A[idx(T)]&endMask)<2)return null;
  let near=A[v]&z,L=[];for(;near;near&=near-1)L.push(idx(near));
  L.sort((a,b)=>pcount(A[a]&z)-pcount(A[b]&z));
  for(const j of L){const r=path(j,z^(1<<j),[...q,j]);if(r)return r;}
  dead.add(key);return null;
 }
 const q=path(root,full^(1<<root),[root]);
 return q?{R,q,rights:q.map((v,i)=>R.find(r=>P[v].includes(r)&&P[q[(i+1)%N]].includes(r)))}:null;
}
function visit(i,k,m,R){
 if(!k){if(m!==full)return null;ncover++;return ham(R);}
 for(let j=i;j+k<=N;j++){const v=visit(j+1,k-1,m|M[j],[...R,j]);if(v)return v;}
 return null;
}
const r=visit(0,10,0,[]);if(r||ncover!==5187)throw Error('ten-address search');
const Q=[2,3,4,0,25,24,19,16,6,22,13,10,21,14,12,26,18,11,1,9,20,5,17,8,15,23,7],R=[1,6,3,3,3,2,2,5,5,5,12,12,12,0,0,0,19,19,20,20,21,21,17,17,17,6,1],names=[0,1,2,3,5,6,12,17,19,20,21],spec=10;
const template=[[{"E":[[0,2],[0,4],[1,3],[1,5],[2,4],[2,5],[3,4],[3,5]],"dist":2,"silent":3,"gone":[[0,4],[1,3],[2,5]],"path":6,"cycles":[]},{"E":[[0,2],[0,4],[1,3],[1,4],[1,5],[2,5],[3,4],[3,5]],"dist":2,"silent":3,"gone":[[0,2],[1,5],[3,4]],"path":6,"cycles":[]}],[{"E":[[0,2],[0,3],[1,4],[1,6],[2,4],[2,5],[3,6],[3,7],[4,7],[5,6],[5,7]],"dist":2,"silent":3,"gone":[[0,3],[1,6],[2,4],[5,7]],"path":8,"cycles":[]},{"E":[[0,2],[0,3],[1,2],[1,4],[1,6],[3,5],[3,7],[4,6],[4,7],[5,6],[5,7]],"dist":2,"silent":3,"gone":[[0,2],[1,6],[3,5],[4,7]],"path":8,"cycles":[]}]];
const C=[],A=[],B=[],ports={};
const n=27;
if(new Set(Q).size!==n||new Set(R).size!==11||R.some(j=>!names.includes(j)))throw Error("route");
for(const tt of template.flat())for(let m=1; m<3**(1+Math.max(...tt.E.flat())); m++){
 const n=1+Math.max(...tt.E.flat()),a=Array(n).fill(0);let x=m;for(let i=0;i<n;i++){a[i]=x%3;x=Math.floor(x/3);}
 const d=tt.E.reduce((s,[i,j])=>s+((a[i]+a[j])%3!==0),0);
 const deg=Array(n).fill(0);for(const [i,j] of tt.E){if((i>>1)===(j>>1))throw Error("same meeting");deg[i]++;deg[j]++;}
 if(d<2||d<3&&!a[0]&&!a[deg.findLastIndex(k=>k===2)])throw Error(JSON.stringify([n,m,tt]));
}
for(let k=0;k<n;k++){
 const j=Q[k], l=R[(k-1+n)%n], r=R[k],same=l===r;
 if(!P[j].includes(l)||!P[j].includes(r))throw Error("unavailable right");
 const rr=[l,...(same?[]:[r]),...P[j].filter(v=>v!==l&&v!==r)], t=template[P[j].length-3][+!same];
 const p=i=>[j,rr[i>>1],i&1].join(":");ports[j]=[p(0),p(same?1:2)];
 if(j===spec&&(!same||P[j].length!==3))throw Error("special must be a same-meeting six-site gadget");
 for(const [i,h] of t.E){
  const e=[p(i),p(h)]; B.push(e);
  if(j===spec ? i%2===h%2 : !t.gone.some(([v,w])=>v===i&&w===h)){
   A.push(e);if(!(j===spec&&i===2&&h===4)) C.push(e);
  }
 }
}
for(let k=0;k<n;k++){const e=[ports[Q[k]][1],ports[Q[(k+1)%n]][0]];A.push(e);B.push(e);C.push(e);}
function oddInEveryComponent(E){
 const K=new Map;for(const [u,v] of B){if(!K.has(u))K.set(u,[]);if(!K.has(v))K.set(v,[]);}
 for(const [u,v] of E){K.get(u).push(v);K.get(v).push(u);}
 const c=new Map;
 for(const u of K.keys())if(!c.has(u)){let odd=false,Q=[u];c.set(u,0);
  for(let i=0;i<Q.length;i++)for(const v of K.get(Q[i])){
   if(!c.has(v)){c.set(v,1-c.get(Q[i]));Q.push(v);}else if(c.get(v)===c.get(Q[i]))odd=true;
  }
  if(!odd)return false;
 }
 return true;
}
if(C.length!==192||A.length!==193||B.length!==288||!oddInEveryComponent(C)||A.some((_,j)=>!oddInEveryComponent(A.filter((_,i)=>i!==j))))throw Error("nested observer");
console.log(JSON.stringify({tenCovers:ncover,dfsCalls:calls,rightLineNames:names,clean:C.length,erasure:A.length,error:B.length,sharedRightReads:27}));

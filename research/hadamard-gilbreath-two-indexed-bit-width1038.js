'use strict';
// Exact finite extension of Riemann's one-digit minimax replay (1490).
// This is a constructive two-digit upper bound, not a global optimum.
// Bit numbering starts at zero. Each branch is trimmed, then receives
// mode-2 bidirectional structural reduction after every exact fold.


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



function halfGaps(){let M=16290089,s=new Uint8Array(M+1),out=new Int32Array(1048576),i=0,b=3;for(let p=3;p*p<=M;p+=2)if(!s[p])for(let j=p*p;j<=M;j+=2*p)s[j]=1;for(let p=5;p<=M;p+=2)if(!s[p]){out[i++]=(p-b)/2;b=p;}if(i!==out.length)throw i;return out;}

const z=setup(2909,halfGaps()),l=967754,h=968226;

function measured(reads){
 let G=[[[]]],ids=new Map([[z.E[l],0]]),filter=new Map();
 for(const q of reads){let a=filter.get(q[0])??[];a.push(q);filter.set(q[0],a);}
 for(let i=l+1;i<=h;i++){let rows=G.at(-1),next=[],to=new Map(),F=filter.get(i)||[];
  for(const [j,id] of ids)for(let y=Math.max(j+1,z.E[i]);y<=z.L[i];y++)if(!((z.C[y]^z.pr[i])&2)&&F.every(([,b,t])=>((z.C[y]>>b)&1)===t)){
   if(!to.has(y)){to.set(y,next.length);next.push([]);}rows[id].push([(z.C[y]-z.C[j])/2,to.get(y)]);}
 G.push(next);ids=to;}
 if(!G.at(-1).length)return null;
 let ix=G.at(-1).map((_,i)=>i);
 for(let k=G.length-2;k>=0;k--){const nr=[],nx=[];for(let a of G[k]){let b=a.filter(([,i])=>ix[i]>=0).map(([v,i])=>[v,ix[i]]);nx.push(b.length?nr.length:-1);if(b.length)nr.push(b);}
  G[k]=nr;ix=nx;}
 return G;
}
function run(reads,cap=1e6){
 let G=measured(reads);if(!G)return {width:0,d:0};
 G=reduce(G,2);let peak=0;
 for(let d=0;d<=168;d++){peak=Math.max(peak,count(G).width);if(peak>=cap)return {width:peak,d:-d};
  if(singleton(G))return {width:peak,d};G=reduce(foldNFA(G,60000),2);
 }throw "not sure";
}

const first=[968194,2];
const fixed=[0,1].map(f=>[0,1].map(t=>run([[...first,f],[968203,5,t]])));
const other=[0,1].map(t=>run([[...first,1],[968207,2,t]]));
if(JSON.stringify(fixed)!==JSON.stringify([[{width:767,d:81},{width:1038,d:139}],[{width:641,d:80},{width:987,d:112}]]))throw Error("fixed replay");
if(!other.every(o=>o.width===873&&o.d===112))throw Error("adaptive replay");
console.log({fixed,other});

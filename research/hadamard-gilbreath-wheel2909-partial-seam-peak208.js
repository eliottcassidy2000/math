'use strict';
// Replays the local P=2909 window [1027900,1028117] from prime 3.
// Base NFA from Kaczynski's 3001-wheel replay at b3897e3; window from Gauss.
// Indexed actual mod-4 labels and endpoints are the only prime data in setup.
// The guarded merge compares all reachable support pairs at the chosen cut.
// Different cuts are certified afresh on the changed graph.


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
function supportTable(G,budget){let ret=[[1n]];for(let i=0;i<G.length-1;i++){let rows=G[i], next=new Set();for(let m0 of ret[i]){let b=new Map();for(let j=0,m=m0;m;m>>=1n,j++)if(m&1n)for(let [v,h] of rows[j])b.set(v,(b.get(v)||0n)|(1n<<BigInt(h)));for(let M of b.values())next.add(M);if(next.size>budget)return ret;}ret.push([...next]);}return ret;}
function safeColors(p,q,w){let b=Array.from({length:w},(_,i)=>1n<<BigInt(i)),adj=b.map(()=>0n);
for(let x of p)for(let y of q)if(!(x&y))for(let i=0;i<w;i++)if(x&b[i])adj[i]|=y;else if(y&b[i])adj[i]|=x;
let rank=adj.map(a=>a.toString(2).replace(/0/g,'').length),order=b.map((_,i)=>i).sort((i,j)=>rank[j]-rank[i]);
let colors=[],g=[];for(let i of order){let j=0;while(j<g.length&&(g[j]&adj[i]))j++;if(j===g.length)g.push(0n);g[j]|=b[i];colors[i]=j;}return {colors,n:g.length};}
function apply(G,B){let p=supportTable(G,B),Q=supportTable(reverse(G),B),best=null,ww=count(G).width;
for(let i=1;i<G.length-1;i++){let w=G[i].length,q=Q[G.length-1-i];if(w<2||!p[i]||!q||p[i].length*q.length*w>2e6)continue;let c=safeColors(p[i],q,w);if(c.n===w)continue;let sc=(w>ww*.9?10000:0)+w-c.n;if(!best||sc>best.sc)best={i,w,...c,sc};}
if(!best)return [G,null];let {i,w,colors,n}=best,old=G[i];G[i]=Array.from({length:n},()=>[]);
for(let j=0;j<w;j++)G[i][colors[j]].push(...old[j]);for(let r of G[i-1])for(let e of r)e[1]=colors[e[1]];return [reduce(G,1),best];}
const z=setup(2909,halfGaps()),left=1027900,right=1028117,T=56;
function check(opt){let G=reduce(make(z,left,right),1),peak=0,edge=0,total=0,hit=[];
for(let d=0;d<=T;d++){if(opt)for(let k=0;k<opt;k++){let note;[G,note]=apply(G,256);if(!note)break;hit.push([d,note.i,note.w,note.n]);}
let c=count(G);peak=Math.max(peak,c.width);edge=Math.max(edge,c.edges);total+=c.edges;if(singleton(G))return {d,peak,edge,total,hit};G=reduce(foldNFA(G,20000),1);}
return {peak,edge,total,hit};}
const result=[check(0),check(1),check(3)]; const expected=[[56,210,2807,75070,0],[56,208,2742,68228,29],[56,208,2708,66386,74]]; for (let i=0;i<result.length;i++){let {d,peak,edge,total,hit}=result[i];if(String([d,peak,edge,total,hit.length])!==String(expected[i]))throw Error("benchmark mismatch");} console.log(result.map(r=>({...r,hits:r.hit.length,hit:r.hit.slice(0,20)})));

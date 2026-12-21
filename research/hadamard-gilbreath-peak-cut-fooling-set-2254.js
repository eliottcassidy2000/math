'use strict';
// Forensic lower bound on the exact 2359-state cut. Base NFA: Kaczynski
// wheel-3001 proof; exact window and state-addressed sampling: Riemann and
// Gauss. Improve the search by grouping supports, then maintaining degree
// while removing neighbors in the graph of pairs that CAN share a state.
// Every witness check is exact. Use --witness to print all paired words.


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

const z=setup(2909,halfGaps());let G=reduce(make(z,967754,968226),2);for(let i=0;i<19;i++)G=reduce(foldNFA(G,60000),2);
const k=G.findIndex(g=>g.length===2359),R=reverse(G);let seed=93871;
function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>8)%n;}
function walk(H,i,j){let r=[];for(;i<H.length-1;i++){const a=H[i][j], e=a[rnd(a.length)];r.push(e[0]);j=e[1];}return r;}
function mask(H,w){let s=[0];const seen=new Int32Array(10000);for(let i=0;i<w.length;i++){let n=[];for(let j of s)for(let [a,t] of H[i][j])if(a===w[i]&&seen[t]!==i+1){seen[t]=i+1;n.push(t);}s=n;}let m=0n;for(let j of s)m|=1n<<BigInt(j);return m;}
const P=new Map(),Q=new Map(), comb=[], seen=new Set();
function sample(w,v){const a=w.join(),b=v.join();if(!P.has(a))P.set(a,mask(G,w));if(!Q.has(b))Q.set(b,mask(R,v));const p=P.get(a),q=Q.get(b),key=p.toString(36)+","+q.toString(36);if(!(p&q))throw "invalid";if(seen.has(key))return;seen.add(key);comb.push({p,q,w,v});}
for(let pass=0;pass<4;pass++)for(let i=0;i<2359;i++)sample(walk(R,R.length-1-k,i).reverse(),walk(G,k,i).reverse());
const n=comb.length, bad=Array.from({length:n},()=>[]);
for(let i=0;i<n;i++)for(let j=0;j<i;j++)if((comb[i].p&comb[j].q)&&(comb[j].p&comb[i].q)){bad[i].push(j);bad[j].push(i);}
let best=[];
function greedy(noise){
 const d=Int32Array.from(bad,b=>b.length),live=new Uint8Array(n).fill(1);let s=[],N=n;
 while(N){
 let j=-1,val=Infinity;for(let i=0;i<n;i++)if(live[i]){let v=d[i]*100+(noise?rnd(noise):0);if(v<val){val=v;j=i;}}
 const reject=[j,...bad[j].filter(i=>live[i])];for(let t of reject){live[t]=0;N--;for(let h of bad[t])d[h]--;}
 s.push(j);
 }
 if(s.length>best.length)best=s;
}
greedy(0);for(let i=0;i<16;i++)greedy(700);
for(let i=0;i<best.length;i++)for(let j=0;j<i;j++){let x=comb[best[i]],y=comb[best[j]];if((x.p&y.q)&&(y.p&x.q))throw "invalid";}
const ans={k,n,best:best.length,witness:best.map(i=>[comb[i].w,comb[i].v.slice().reverse()])};if(k!==437||n!==2967||best.length!==2254)throw Error("replay mismatch"); console.log({k,n,best:best.length}); if(process.argv.includes("--witness"))console.log(JSON.stringify(ans.witness));

'use strict';
// Fixed extra banks, full million-gap indexed mod-4 tape, and only the
// two outer panel primes are indexed anchors. No interior forced-boundary
// assumption: the scan starts/ends in the exact earliest/latest corridors.
// Any scanned word extends using the earliest prefix and latest suffix;
// interior observations lie strictly between the extreme boundary values.
// Min-plus cost is the smallest number of bank statements a rival violates.
// Compare adjacent integer cutoffs, which differ by one sieve prime;
// monotonicity then makes each threshold sharp for the fixed bank.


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


const hh=halfGaps(),A=968100,B=968300,N=B-A+1;
const bank={"p":6,"c":3,"n":1,"w":[14957573,14957633,14957653,14957681,14957729,14957737],"x":[14957561,14957581,14957741]},banks=[{"p":15,"c":8,"n":1,"w":[14957573,14957633,14957653,14957681,14957729,14957737,14957771,14957809,14957821,14957849,14957863,14957947,14958103,14958107,14958127],"x":[14957561,14957581,14957741,14957759,14957801,14957837,14958007,14958131]},{"p":14,"c":9,"n":1,"w":[14957573,14957633,14957653,14957681,14957729,14957737,14957771,14957809,14957821,14957849,14957947,14958103,14958107,14958127],"x":[14957561,14957581,14957741,14957759,14957801,14957827,14957837,14958007,14958131]}];
function probe(P){let K=setup(P,hh),low=K.E[A],high=K.L[B],V=K.C;
 function one(bank,all){
  const W=new Set(bank.w),D=new Set(bank.x);
  if([...W,...D].some(x=>x<=V[K.L[A]]||x>=V[K.E[B]])) throw "bank not internal";
  let g=new Int16Array(N+1).fill(300),b=new Int16Array(N+1).fill(300);g[0]=0;
  for(let j=low;j<=high;j++){
    let x=V[j],sk=Number(W.has(x)),tk=Number(D.has(x));
    let G=g.map(y=>y+sk),H=b.map(y=>y+sk);
    for(let i=0;i<N;i++){let r=A+i;if(j<K.E[r]||j>K.L[r]||((x^K.pr[r])&2))continue;
      const bad=(all?(968184<=r&&r<=968208):r===968185)&&x!==K.pr[r];
      if(bad)H[i+1]=Math.min(H[i+1],g[i]+tk);else G[i+1]=Math.min(G[i+1],g[i]+tk);
      H[i+1]=Math.min(H[i+1],b[i]+tk);
    }g=G;b=H;
  }
  if(g[N])throw "not truth";return b[N];
 }
 return [P,one(bank,false),...banks.map(b=>one(b,true))];
}
const r=[598,599,1300,1301,1618,1619,2382,2383].map(probe);
const expect=[[598,0,0,0],[599,1,0,0],[1300,1,0,0],[1301,2,0,0],[1618,2,0,0],[1619,2,1,1],[2382,2,1,1],[2383,2,2,2]];
if(JSON.stringify(r)!==JSON.stringify(expect))throw Error("threshold replay");console.log(r);

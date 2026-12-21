# Rank-one counts by positive port weighting, without deleting a state

[Lagrange's five-port Gram diagnostic](./lagrange-gilbreath-semantic-splits-by-synchronized-tensor-gram.md) finds a cut where deleting old states restores rank one. There are actual wheel cuts where **every** old state is indispensable to the Boolean language but a positive integer reweighting still restores rank one. The [anchored wheel audit](./nemenyi-gilbreath-anchored-splits-2909-wheel-audit.md) provided smaller nontrivial cuts to test. The assertion concerns the newly weighted path counts, not preservation of original multiplicities.

## Exact test for two rank-two shores, at any width

Let A and B be the left and right prefix/suffix count matrices, both of column rank two, and AL, BL any two independent rows from their respective shores. The rank of A diag(w) B^t equals that of AL diag(w) BL^t: multiplying the smaller matrix by the two full-column-rank row reconstruction matrices does not alter rank. By Cauchy–Binet the determinant is

    F(w) = sum over i<j of det(AL[:,i,j]) det(BL[:,i,j]) w_i w_j.

A strictly positive weight vector makes the transfer rank one iff all the coefficients vanish or at least one is positive and one negative. If the nonzero coefficients share a sign, positive weights cannot cancel. With opposite signs, make each of those two corresponding pairs dominate by taking its two weights large and the rest 1. This yields two positive rational vectors with opposite-sign values. Change their coordinates one at a time: at a sign crossing F is affine in that coordinate, so rational interpolation produces a positive rational root. Scale by a common denominator for positive integers. For a nonempty trimmed cut, the transfer cannot be the zero matrix at positive weights, so zero determinant means rank one. This criterion does not extend unchanged when either shore has rank above two.

At three ports, dividing out w0·w1·w2 makes the determinant a linear equation in reciprocal weights. A positive solution can be found without a search. A positive diagonal preserves every zero/nonzero entry, so rank one certifies exact Boolean independence. The operation can be read as an integer weight on crossing paths through each port; it does not remove a port.

## Actual 2,909-wheel seam

Window [966730,967202), row 20, cut 302 relative to the current window origin. In its block between one-vertex seams, the distinct left profiles are (1,2,1), (1,1,0), (0,1,1); right profiles are (1,0,1), (0,1,1). The two rank-two shores give coefficients (1,−1,−1) for (w1w2,w0w2,w0w1), up to a common nonzero scalar. Thus 1/w0=1/w1+1/w2. The unique minimum sum positive integer choice is (1,2,2): since w0 is strictly less than w1 and w2, all solutions have sum at least five, and equality fixes this triple.

The unweighted transfer on the distinct profiles is [[2,3],[1,1],[1,2]], of rank two. Weighting yields [[3,6],[1,2],[2,4]], of rank one. Yet each old port is necessary: using the displayed row order, the pairs (left 2,right 1), (left 2,right 2), and (left 3,right 1) have unique realizing ports 0, 1, and 2 respectively (left/right numbered starting from 1). No deletion alone can restore rank one without removing accepted words. This is an arithmetic-wheel instance of the difference between support, physical port retention, and the weighted transfer. Eight width-three split occurrences in the five audited windows with successful cuts admitted positive repair; occurrences can overlap or be translations. There is no claimed reduction of the sieve cutoff or of the large peak width.

## Runnable replay

The script profiles each candidate only after the exact anchored Boolean check. It uses BigInt for determinants and weights. Run as a JS function body. It returns the eight inspected occurrences and their exact profile matrices.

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



// Audit guarded blocks between structural cuts. No failed guard is called a nonsplit.
function profiles(H,k){
 let S=[[1n]];
 for(let t=0;t<k;t++){
   const T=new Map;
   for(const U of S){const m=new Map;
     for(let i=0;i<U.length;i++)if(U[i])for(const [a,j] of H[t][i]){
       if(!m.has(a))m.set(a,H[t+1].map(()=>0n));m.get(a)[j]+=U[i];
     }
     for(const V of m.values())T.set(V.join(","),V);
   }
   S=[...T.values()];if(S.length>4096)return null;
 }return S;
}
function minor(a,b,i,j){return a[i]*b[j]-a[j]*b[i];}
function basis2(A){
 const a=A[0],b=A.find(b=>a.some((_,i)=>a.some((_,j)=>minor(a,b,i,j)!==0n)));
 if(!b)return false;
 const i=a.findIndex((_,i)=>a.some((_,j)=>minor(a,b,i,j)!==0n)),j=a.findIndex((_,j)=>minor(a,b,i,j)!==0n);
 const D=minor(a,b,i,j);
 if(A.some(u=>u.some((x,k)=>D*x!==minor(u,b,i,j)*a[k]+minor(a,u,i,j)*b[k])))return null;
 return [a,b];
}
function weighted(H,k){
 const A=profiles(H,k),B=profiles(reverse(H),H.length-1-k);
 if(!A||!B)return null;
 const a=basis2(A),b=basis2(B);if(!a||!b)return {kind:a===false||b===false?"trivial":"rankHigh"};
 const v=[[1,2],[0,2],[0,1]].map(([i,j])=>minor(...a,i,j)*minor(...b,i,j));
 const raw=v.reduce((a,b)=>a+b,0n);
 if(!raw)return {kind:"already"};
 if(!v.some(x=>x<0n)||!v.some(x=>x>0n))return {kind:"impossible",v:v.map(String)};
 const p=v.reduce((a,x)=>x>0n?a+x:a,0n),m=v.reduce((a,x)=>x<0n?a-x:a,0n);
 const z=v.map(x=>x>0n?m:x<0n?p:1n);
 const w=z.map((_,i)=>z.reduce((a,x,j)=>i===j?a:a*x,1n));
 const C=A.map(u=>B.map(b=>u.reduce((s,x,i)=>s+x*b[i]*w[i],0n)));
 if(C.some(u=>u.some((x,i)=>x*C[0][0]!==u[0]*C[0][i])))throw Error("rank repair");
 return {kind:"repaired",v:v.map(String),w:w.map(String),A:A.map(u=>u.map(String)),B:B.map(u=>u.map(String))};
}
const Weighted=[];

function asides(G){
 let arrays=[[[1]]],S=arrays[0],test=0;
 for(let k=0;k<G.length-1;k++){
   let T=G[k+1].map(()=>[]),n=0;
   for(let i=0;i<S.length;i++)for(const U of S[i]){
      let F=new Map;
      for(let b=U;b;b&=b-1){const j=31-Math.clz32(b&-b);
          for(const [v,h] of G[k][j])F.set(v,(F.get(v)||0)|(1<<h));}
      for(const [v,h] of G[k][i]){
        const V=F.get(v),A=T[h];
        if(A.some(X=>(X&V)===X))continue;
        T[h]=A.filter(X=>(X&V)!==V);n+=1+T[h].length-A.length;T[h].push(V);
      }
      if(n>2048)return null;
   }
   arrays.push(T);S=T;
 }
 return arrays;
}
function audit(G,t,l){
 let last=0,blocks=0,tried=0,opens=[],skipped=0,nontriv=[];
 for(let hi=1;hi<G.length;hi++)if(G[hi].length===1){
  if(hi-last>1){
   const H=G.slice(last,hi+1);
   if(H.length>65||H.some(x=>x.length>25))skipped++;
   else {
    const S=asides(H),T=asides(reverse(H));blocks++;
    if(!S||!T)skipped++;
    else for(let k=1;k<H.length-1;k++){
      const a=S[k].flat(),b=T[H.length-1-k].flat(),w=H[k].length;
      tried++;
      if(a.every(U=>b.every(V=>U&V))){const same=[last+k,w,new Set(a).size,new Set(b).size,hi-last];opens.push(same);const choices=(U,V)=>H.slice(U,V).some(y=>new Set(y.flat().map(e=>e[0])).size>1);if(choices(0,k)&&choices(k,H.length-1)){nontriv.push(same);if(w===3)Weighted.push([l,t,last+k,weighted(H,k)]);}}
    }
   }
  }last=hi;
 }return {blocks,tried,opens,skipped,nontriv};
}
function window(l,h){
 let G=reduce(make(Z,l,h),1), out=[],width=0,checks=0,skips=0,t=0,successes=0,nontriv=0,first=null,peakAt=null, reducedWidth=0;
 for(;t<=168;t++){
  if(G.at(-1).length!==1)throw Error("untrim");
  const W=count(G).width;if(W>width){width=W;peakAt=t;}
  if(singleton(G))break;
  const A=audit(G,t,l); checks+=A.tried;skips+=A.skipped;successes+=A.opens.length;nontriv+=A.nontriv.length;if(!first&&A.nontriv.length)first=[t,...A.nontriv[0]];
  for(const a of A.opens)if(out.length<15)out.push([t,...a]);
  G=reduce(foldNFA(G,60000),1);
 }
 return {l,h,t,width,peakAt,checks,skips,successes,nontriv,first,out}
}
for(const [l,h] of [[966730,967202],[966474,966946],[968266,968738],[966986,967458],[968522,968994]])window(l,h);if(Weighted.length!==8||Weighted.some(r=>r[3]?.kind!=='repaired'))throw Error('weighted audit');return Weighted;};return replay(2909);
```

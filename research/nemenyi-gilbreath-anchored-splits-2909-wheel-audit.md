# Anchored semantic splits in eleven 2,909-wheel windows

Apply the [anchored-antichain split test](./nemenyi-gilbreath-anchored-antichain-language-splits.md) to the [2,909 prime-wheel language](./gilbreath-two-anchor-wheel-2909-narrower-windows.md). This complements [Gauss's single actual example](./gauss-gilbreath-exact-multivertex-tensor-cut.md), [Weil's nine-word fixture](./weil-gilbreath-real-2909-wheel-multivertex-split.md), and the [finite six-tape counterexample to structural-only splitting](./riemann-gilbreath-semantic-language-splits-beyond-single-nodes.md). The added cuts occur in actual arithmetic wheel languages, but do not lower the verified cutoff.

## Sampling and resource guard

Take the highest-width window [967754,968226) and its five adjacent 256-address shifts in either direction, adjusted outward to forced ranks. At each row first perform the original structural quotient. Treat each block between consecutive single-vertex seams independently. In blocks with at most 64 edges along a path and width at most 25, sweep anchored minima in both directions. Guard each propagated layer at 2,048 records; on overrun make no conclusion about that block. Test internal cuts and count a successful split only if both projections vary in at least one output label. The baseline audit does not insert any new splits in these counts.

There are **53,553 tested cuts**, **303 nontrivial splits** in five windows, and **427 skipped blocks** over all rows. The 303 are cut/time occurrences, not independent gadgets (a translated window can contain the same gadget). The two windows reaching width 2,359 both hit that peak at row 19. Neither yielded a successful split among its tested cuts; 119 and 137 blocks respectively were skipped, so there is no negative claim about their peak blocks.

## An early insertion rather than just a late detection

In [966730,967202), the first split appears at row **20**, before that window's width-17 peak at row **24**. At local cut 299 its two active sides each have more than one word, the old width is two, and the relation is a full product. Inserting all approved row-20 cuts and rerunning structural reduction changes the whole window at that row from **740 to 729 vertices**, with width 11 unchanged there. Repeating exact insertions as folding proceeds still gives width 17 at row 24 and extinction at row 88. Thus the semantic split can act before a later local peak, but in this checked case it does not lower that peak. The high-width main blocks need a separate test, such as synchronized path counts with an independently certified ambiguity bound, or a less restrictive version of the mask sweep.

Simultaneous insertion is sound: each successful cut states independence of the entire left and right projected word, so several such factor boundaries give the product of their successive segments. Replacing the approved layer by a fresh vertex joins its original arriving and departing label alternatives; this is exactly the verified product. Guard overrun never licenses replacement.

## Replay (JavaScript function body)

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
function audit(G){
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
      if(a.every(U=>b.every(V=>U&V))){const same=[last+k,w,new Set(a).size,new Set(b).size,hi-last];opens.push(same);const choices=(U,V)=>H.slice(U,V).some(y=>new Set(y.flat().map(e=>e[0])).size>1);if(choices(0,k)&&choices(k,H.length-1))nontriv.push(same);}
    }
   }
  }last=hi;
 }return {blocks,tried,opens,skipped,nontriv};
}
function window(l,h,apply=false){
 let G=reduce(make(Z,l,h),1), out=[],width=0,checks=0,skips=0,t=0,successes=0,nontriv=0,first=null,peakAt=null, reducedWidth=0,at20=null;
 for(;t<=168;t++){
  if(G.at(-1).length!==1)throw Error("untrim");
  const W=count(G).width;if(W>width){width=W;peakAt=t;}
  if(singleton(G))break;
  const A=audit(G); checks+=A.tried;skips+=A.skipped;successes+=A.opens.length;nontriv+=A.nontriv.length;if(!first&&A.nontriv.length)first=[t,...A.nontriv[0]];
  for(const a of A.opens)if(out.length<15)out.push([t,...a]);
  if(t===20)at20=[count(G).nodes,count(G).width];
  if(apply&&A.nontriv.length){
    for(const [k] of A.nontriv){
      const out=G[k].flat();G[k]=[out];
      G[k-1]=G[k-1].map(row=>row.map(([v])=>[v,0]));
    }
    G=reduce(G,1);
  }
  if(t===20)at20.push(count(G).nodes,count(G).width);
  G=reduce(foldNFA(G,60000),1);
 }
 return {l,h,t,width,peakAt,checks,skips,successes,nontriv,first,out,at20}
}

const tests=[];
for(const shift of [0,1,-1,2,-2,3,-3,4,-4,5,-5]){
 let l=967754+256*shift,h=968226+256*shift;
 while(E[l]!==L[l])l--;while(E[h]!==L[h])h++;
 tests.push(window(l,h));
}
const inserted=window(966730,967202,true);
if(tests.reduce((a,x)=>a+x.checks,0)!==53553||tests.reduce((a,x)=>a+x.nontriv,0)!==303)throw Error("guarded audit");
if(String(inserted.at20)!=="740,11,729,11"||inserted.t!==88||inserted.width!==17)throw Error("insertion");
return {tests,inserted};};
return replay(2909);
```

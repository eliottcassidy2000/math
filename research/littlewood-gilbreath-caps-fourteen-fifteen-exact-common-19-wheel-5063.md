# The full 19-wheel maxima at caps fourteen and fifteen both equal 5063

This closes the narrow [named-tail bracket](littlewood-gilbreath-caps-fourteen-fifteen-common-recurrent-core-extinction.md). **Exact finite wheel maximum 5063** at both half-gap caps14 and15. This is an unconditional actual-prime upper bound under the stated cap, not an all-prime-admissible lower bound. Unlike the relaxed 5064/5065 bounds, the two extrema now coincide even after paying for the actual phases of exterior tails.

The common acyclic 19-lift of the 17-wheel recurrent core has exact longest length 5052. For the full graph, a run avoiding the core is bounded by 2111/3509, so any possible improvement over 5052 intersects it. Let f(v), b(v) be the longest exterior prefix/suffix at v in the old 17-wheel, and D(u) the forward potential on the valid 19-lift vertices initialized to f. The weighted relaxed maxima D(u)+b(v) are 5064,5065.

**Exact tail test** for a core or exterior vertex u, named residue r mod19, direction (prefix/suffix) and required length a: recursively read only outside-core neighboring states, subtract one from the required length, reject if the old longest prefix/suffix is less than the required length or if the four marked prime positions hit zero mod19. Memoize the tuple. Every true path through the core has a prefix/suffix of the given type, and the recursion is equivalent to their existence. It also works for a shorter prefix/suffix because one can trim the far endpoint.

Initialize best=5052 (attained inside the core). For every potential endpoint u with D(u)+b(v)>=best, check just the possible suffix lengths from b down to max(0,best-D(u)). Keep the longest actual suffix. Then sweep the core DAG backward, propagating future(u)=max(actual suffix at u, 1+future(v) on actual edges). For every possible start with f(v)+future(u)>best, ask the memoized exact prefix test for the few lengths that can improve best. This updates best only with a real path. Skipping a node whose optimistic score does not reach the current best is safe: all longer actual paths would have survived that necessary bound. The same reasoning certifies both ends and the whole path; no independent arbitrary modulus phase is attached retrospectively.

|cap|optimistic max|exact max|candidate endpoints tested|candidate roots tested|prefix memo states|suffix memo states|
|---:|---:|---:|---:|---:|---:|---:|
|14|5064|5063|124|6|37|418|
|15|5065|5063|148|7|53|493|

Both witnesses have true prefix length9 and true remaining length5054, with residue15 mod19 at the shared core start. The added cap15 letter buys no extra length even in the full 19-wheel. This is the deterministic dual of the [bounded-excess physical solver](https://github.com/eliottcassidy2000/math/commit/33bca5ba8d040cfdd1ff5b5a97c2e18312059a13): keep only the tiny slack band allowed by a verified upper and lower, and retain the actual integer phase for the final physical check.

## Replay
```js
function run(){

const H=14,W=15015,N=H**3,idx=(a,b,c)=>((a-1)*H+b-1)*H+c-1,T=[],A=[],R=[];
for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++){T.push([a,b,c]);A.push([]);R.push([]);}
for(let k=0;k<N;k++){let [a,b,c]=T[k];for(let d=1;d<=H;d++){let x=Math.abs(a-b),y=Math.abs(b-c),z=Math.abs(c-d),v=Math.abs(Math.abs(x-y)-Math.abs(y-z));if(v&&v%3===0){let j=idx(b,c,d);A[k].push([j,d]);R[j].push([k,d]);}}}
const P0=new Uint8Array(W);for(let x=0;x<W;x++){let a=x,b=W;while(b)[a,b]=[b,a%b];P0[x]=+(a===1);}
let map0=new Int32Array(N*W),states=[];
for(let t=0;t<N;t++){if(!A[t].length&&!R[t].length)continue;let [a,b,c]=T[t];for(let x=0;x<W;x++)if(P0[x]&&P0[(x+a)%W]&&P0[(x+a+b)%W]&&P0[(x+a+b+c)%W]){let s=t*W+(x+a+b+c)%W;map0[s]=states.length+1;states.push(s);}}
let edges=states.map(()=>[]),ind=new Uint8Array(states.length);
for(let k=0;k<states.length;k++){let s=states[k],t=Math.floor(s/W),x=s%W;for(let [tt,d] of A[t]){let v=map0[tt*W+(x+d)%W]-1;if(v>=0){edges[k].push([v,d]);ind[v]++;}}}


const p=17,M=states.length*p,ok=new Uint8Array(M),indeg=new Uint8Array(M),outdeg=new Uint8Array(M),Q=new Int32Array(M),rev=states.map(()=>[]);let nv=0,E=0;
for(let i=0;i<states.length;i++){let [a,b,c]=T[Math.floor(states[i]/W)];for(let r=0;r<p;r++)if(r&&((r-c)%p+p)%p&&((r-c-b)%p+p)%p&&((r-c-b-a)%p+p)%p){ok[i*p+r]=1;nv++}}
for(let i=0;i<states.length;i++)for(let[j,d]of edges[i]){rev[j].push([i,d]);for(let r=0;r<p;r++)if(ok[i*p+r]&&ok[j*p+(r+d)%p]){indeg[j*p+(r+d)%p]++;outdeg[i*p+r]++;E++}}
let tail=0;for(let i=0;i<M;i++)if(ok[i]&&!indeg[i])Q[tail++]=i;let D=new Uint16Array(M),mf=0;for(let h=0;h<tail;h++){let u=Q[h],i=Math.floor(u/p),r=u%p;for(let[j,d]of edges[i]){let v=j*p+(r+d)%p;if(ok[v]){D[v]=Math.max(D[v],D[u]+1);mf=Math.max(mf,D[v]);if(--indeg[v]===0)Q[tail++]=v}}}let F=tail,front=D.slice();
tail=0;for(let i=0;i<M;i++)if(ok[i]&&!outdeg[i])Q[tail++]=i;D.fill(0);let mb=0;for(let h=0;h<tail;h++){let v=Q[h],j=Math.floor(v/p),r=v%p;for(let[i,d]of rev[j]){let u=i*p+(r-d+p)%p;if(ok[u]){D[u]=Math.max(D[u],D[v]+1);mb=Math.max(mb,D[u]);if(--outdeg[u]===0)Q[tail++]=u}}}let B=tail,C=0,coreHist={};for(let i=0;i<M;i++)if(ok[i]&&indeg[i]&&outdeg[i]){C++;let t=T[Math.floor(states[Math.floor(i/p)]/W)],m=Math.max(...t);coreHist[m]=(coreHist[m]||0)+1}
let back=D,cores=[],cm=new Int32Array(M).fill(-1);for(let i=0;i<M;i++)if(ok[i]&&indeg[i]&&outdeg[i]){cm[i]=cores.length;cores.push(i)}
// valid phase-19 lifted core and exact topological order
const q=19,K=cores.length*q,good=new Uint8Array(K),degree=new Uint8Array(K),dp=new Uint16Array(K),Q2=new Int32Array(K),ts=cores.map(u=>Math.floor(states[Math.floor(u/p)]/W));
let nr=0,ne=0;for(let i=0;i<cores.length;i++){let[a,b,c]=T[ts[i]];for(let r=0;r<q;r++)if(r&&((r-c)%q+q)%q&&((r-c-b)%q+q)%q&&((r-c-b-a)%q+q)%q){let u=i*q+r;good[u]=1;dp[u]=front[cores[i]];nr++}}
let G=cores.map(u=>{let i=Math.floor(u/p),r=u%p;return edges[i].map(([j,d])=>[cm[j*p+(r+d)%p],d]).filter(([j])=>j>=0)});
for(let i=0;i<cores.length;i++)for(let[j,d]of G[i])for(let r=0;r<q;r++)if(good[i*q+r]&&good[j*q+(r+d)%q]){degree[j*q+(r+d)%q]++;ne++;}
let T2=0,max=0,arg=-1;for(let i=0;i<K;i++)if(good[i]&&!degree[i])Q2[T2++]=i;
for(let h=0;h<T2;h++){let u=Q2[h],i=Math.floor(u/q),r=u%q,val=dp[u]+back[cores[i]];if(val>max){max=val;arg=u}for(let[j,d]of G[i]){let v=j*q+(r+d)%q;if(good[v]){dp[v]=Math.max(dp[v],dp[u]+1);if(--degree[v]===0)Q2[T2++]=v}}}
function valid19(u,r){let[a,b,c]=T[Math.floor(states[Math.floor(u/p)]/W)];return r&&((r-c)%q+q)%q&&((r-c-b)%q+q)%q&&((r-c-b-a)%q+q)%q}
let memoF=new Map(),memoB=new Map();
function tailOK(u,r,dir,need){if(need<=0)return true;let memo=dir?memoB:memoF,dist=dir?back:front,key=(u*q+r)*2048+need;if(memo.has(key))return memo.get(key);if(dist[u]<need)return false;let j=Math.floor(u/p),s=u%p,found=false;for(let [i,d] of (dir?edges[j]:rev[j])){let t=(s+(dir?d:-d)+p)%p,z=i*p+t,rr=(r+(dir?d:-d)+q)%q;if(ok[z]&&cm[z]<0&&dist[z]>=need-1&&valid19(z,rr)&&tailOK(z,rr,dir,need-1)){found=true;break}}memo.set(key,found);return found}
let future=new Int16Array(K).fill(-1),endCount=0,rootCount=0,best=5052,witness=null;
for(let h=T2-1;h>=0;h--){let u=Q2[h],i=Math.floor(u/q),r=u%q,limit=back[cores[i]];if(dp[u]+limit>=best){endCount++;for(let k=limit;k>=Math.max(0,best-dp[u]);k--)if(tailOK(cores[i],r,1,k)){future[u]=k;break}}
for(let[j,d]of G[i]){let v=j*q+(r+d)%q;if(future[v]>=0)future[u]=Math.max(future[u],future[v]+1)}
if(future[u]>=0&&front[cores[i]]+future[u]>best){rootCount++;for(let k=front[cores[i]];k>best-future[u]&&k>=0;k--)if(tailOK(cores[i],r,0,k)){best=k+future[u];witness={phaseCore:cores[i],r,prefix:k,rest:future[u]};break}}
}
return {H,weightedMax:max,exact:best,endCount,rootCount,memoF:memoF.size,memoB:memoB.size,witness}

}
let r=run();if(r.exact!==5063)throw Error("upper/lower mismatch");console.log(r);
```
Set H=15 to check the other cap. The actual prime starts at or below 19 were independently scanned in the preceding note. No global Gilbreath bound or proof.

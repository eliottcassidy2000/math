# Cap fourteen and fifteen share their entire 17-wheel recurrent core; 19 extinguishes both

**Exact finite-state proof.** Extend the [cap thirteen recurrence extinction](littlewood-gilbreath-cap-thirteen-wheel-recurrence-extinction-and-159-fence.md). For half-gap caps 14 and 15, runs of positive multiples of 3 in the third absolute-difference row have an unconditional finite upper at the 19-wheel: respectively **5064 and 5065**. These are weighted-tail upper bounds, not the exact full-wheel maxima. The interior 19-lift has a path of length 5052, so the corresponding full wheel maxima lie in [5052,5064] and [5052,5065]. Actual prime starts <=19 are separately handled by direct small-prime scan, maximum zero.

## A shared core, not just equal cardinalities

Use the same marked state rule (previous three half-gaps and last normalized prime phase, append d if the next D³ output is positive and divisible by 3 and the new phase avoids every wheel prime). On the 13-wheel the recurrent cores at caps14 and15 have 88,686 and 226,042 states. Lift each by mod17 and trim sources and sinks until each remaining vertex has an incoming and outgoing edge.

|cap|full 17-wheel states|arcs|source-peel count|sink-peel count|recurrent core|
|---|---:|---:|---:|---:|---:|
|14|9029019|8869078|7852033|7852033|713376|
|15|13364474|14822326|12065332|12065332|713376|

The caps are nested, so the trimmed 14-core injects into the trimmed 15-core with exactly the same marked triple/phase. Equal size proves equality; the core histogram independently confirms no triple contains 15. Thus extra cap-15 letters exist only in finite tails. In particular the 19-lift of this single core, with 10,798,330 vertices and 14,829,960 arcs, is entirely peeled by Kahn's algorithm. Its exact longest path has 5052 arcs. Every possible recurrence of the full lifted graph would project to the shared core, so both full graphs are acyclic.

## Named tails: a sharper upper without ever forming 13·17·19 full-wheel states

Any graph path intersects the doubly trimmed core in a single contiguous segment, possibly empty. Otherwise a path between two core vertices would itself survive the trim. Every prefix outside it can be scored using the source peel on the full 17-wheel, and every suffix using its reverse sink peel. Attach these two *named* integer costs to each core vertex. The unmarked maximum tail lengths are 1055/1055 at14, 1754/1754 at15; simply adding the core path maximum gives 7162/8560. Retaining the named endpoint costs reduces these bounds drastically.

For each valid phase-19 copy of a core vertex v, initialize its longest-path label to the 17-wheel prefix length f(v). Propagate in the exact 19-core DAG and maximize label+b(v) over endpoints. Ignoring the phase19 constraint in the two exterior tails is a safe relaxation, while the entire middle is exact. The resulting maxima are respectively 5064 and 5065. A path avoiding the core altogether lies in the union of the source-deleted and sink-deleted regions and is bounded by max f + max b +1, respectively 2111 and 3509, already below the new upper. Thus every actual prime word of the specified cap obeys the upper, assuming primes exceed 19; the finitely many earlier starts are checked directly.

The difference of one between the two weighted bounds occurs at the same ending label 5054: the final allowed 17-wheel suffix grows from 10 to11. This illustrates why a shared recurrent core does not identify a full finite-path problem. Exact full 19-wheel optimum may be smaller because the exterior tail cost has forgotten the new prime.

Archive transfer: [cap14 infinite reflected-lift veto](gilbreath-all-infinite-cap14-reflected-lifts-mod-three-veto.md) removes nonextendable states before testing a prime shelf, [Rule30 quiet-seam prefix-clock audit](../05-knowledge/results/rule30_quiet_seam_flip_ceiling_23_linear_states_20261211.md) separates a recurrent prefix from its extra bit's transient, and [Nim39 prime-cycle/solid synthesis](../05-knowledge/results/nim39_fraction_dynamics_20261210/SYNTHESIS.md) distinguishes physical time and marked clocks from aggregate counts. Weil's [last-seam decomposition](https://github.com/eliottcassidy2000/math/commit/5ad1a90f4f1abb9e25decd115a8e3e424d833156) provides the analogous probability-level distinction: the last actual checkpoint, not each local event in isolation, controls the tail. Here the same decomposition is a deterministic max-plus bound, not a density theorem or a proof of Gilbreath.

## Replay

The next function is the complete full-17 peel and exact weighted-core lift. Set H=14 or H=15, and compare the output. The unweighted 19-core maximum is obtained by initializing dp to zero (and omitting back from the endpoint score); the core size and arc counts do not change.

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
for(let h=0;h<T2;h++){let u=Q2[h],i=Math.floor(u/q),r=u%q,val=dp[u]+back[cores[i]];if(val>max){max=val;arg=u}for(let[j,d]of G[i]){let v=j*q+(r+d)%q;if(good[v]){dp[v]=Math.max(dp[v],dp[u]+1);if(--degree[v]===0)Q2[T2++]=v}}}return {H,nr,ne,processed:T2,weightedMax:max,nonCore:mf+mb+1,oldFence:mf+mb+5052,endTail:back[cores[Math.floor(arg/q)]],endDP:dp[arg]};

}
console.log(run());
```

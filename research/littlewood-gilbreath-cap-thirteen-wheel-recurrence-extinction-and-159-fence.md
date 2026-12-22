# Cap thirteen: recurrent 13-wheel extinguished at 17; exact 53-wheel ceiling 159

**Proved by complete finite-state computation.** For any sequence of consecutive odd primes with the participating half-gaps at most 13, a run of strictly positive multiples of 3 in the third absolute-difference row has length at most 159. This is unconditional on actual primes, but does not show actual attainment. The exact maximum over FULL all-prime-admissible words is still between 137 and 159. The finite wheel maxima below are sharp for their respective wheel models.

The [first recurrent wheel](littlewood-gilbreath-cap-thirteen-first-recurrent-wheel-shortest-winding.md) has 560719 states, 517604 arcs, and a 22260-state cyclic core at cap13, on W=15015. Every cycle in a lifted wheel projects to a closed walk in the original graph and hence into its recurrent core. Lift just this core with a residue modulo17, rejecting any state whose last four prime positions include residue zero. The lifted graph has 291354 vertices, 341526 arcs, ALL removed by Kahn deletion. Its longest path is 661. Thus just one new prime extinguishes every recurrence, not merely repetitions of our previously found 1816-step word.

Lifting the original full graph to 17 instead gives 7357683 states, 6320804 arcs, all deleted, exact longest path **673**. (The 661 internal maximum excludes finite tails outside the recurrent core.) State (a,b,c,r) consists of the three newest half-gaps and last prime phase after absorbing division by 2 into the modular coordinate. Append d if D³(a,b,c,d) is a positive multiple of 3 and the new prime phase is nonzero at each wheel prime. A path of k arcs corresponds to k positive third-row cells. Every state has legitimate initial four prime positions in the wheel model.

### Safe two-ended pruning admits much larger wheels

Let f(v),b(v) be longest prefix and suffix distances in the current lifted DAG. A path of length at least N through v implies f(v)+b(v)>=N. Remove all other states before the next prime lift. Recompute f,b after each lift; the projection of a long lifted path to the old graph is a path of the same length, so no actual long path is lost. In topological order the new prime's phase copies of each vertex occur consecutively, and every edge still advances in this order. This is the longest-path analogue of Euler's [shortest common odd-table prefix sweep](https://github.com/eliottcassidy2000/math/commit/b275b5003c2d50873a15c191f99d664b926b1713): retain the actual phase and a one-direction cost, but prune with *both* endpoint costs before lifting. Here no cyclic optimization assumption is needed after the 17-wheel becomes acyclic.

With N=138 the complete exact maxima through successive primes, and the number of states retained to lift next, are:

|prime|valid lifted states (after prior trims)|arcs|maximum|states on paths of length at least 138|
|---|---:|---:|---:|---:|
|17|7357683|6320804|673|504603|
|19|7642161|8339562|292|519761|
|23|9902663|10431564|237|330854|
|29|8275956|8586534|210|262608|
|31|7091908|7246190|187|134000|
|37|4423286|4493536|187|172422|
|41|6379614|6448216|177|201924|
|43|7875036|7894344|169|321948|
|47|13843764|13864032|160|688686|
|53|33745614|33716736|159|2047216|

All maxima exceed the retained threshold and therefore are exact over the full respective wheel. The inherited [all-prime-admissible 137 witness at cap11/12](littlewood-gilbreath-cap-twelve-exact-137-positive-three-run.md) applies at cap13. The latter article independently checked every actual start <=149 and maximum1 at cap12; the small cap13 boundary is checked below, separately, because a prime at or below the last wheel cutoff could equal that wheel prime. For starts >53 the upper bound follows immediately by avoidance of zero. This is a finite-cap positive-divisibility bound in the deterministic program of [Chase, Hunter and Tao](https://arxiv.org/abs/2607.08712), not an all-depth or Cramér-scale prime gap bound.

Three archive roots: [November word-law Markov-state audit](../05-knowledge/results/word_law_markov_20261109/audit/aud_markov_states.py) trims actual states before extracting spectral data; [finite Sidon automaton cutoff](../05-knowledge/results/lagrange_erdos41_finite_sidon_prefix_linear_state_cost_20261210.md) distinguishes repeatable core from finite tails and proves a finite-state obstruction; [May tournament summand recursive graph](../07-reflections/metagraph-summand-recursive.md) treats SCC factors separately from genuine new connected structure. Only these exact mechanisms transfer, not the old note's heuristic H-spectrum depth.

## Exact replay through 53

```js
function run(){

const H=13,W=15015,N=H**3,idx=(a,b,c)=>((a-1)*H+b-1)*H+c-1,T=[],A=[],R=[];
for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++){T.push([a,b,c]);A.push([]);R.push([]);}
for(let k=0;k<N;k++){let [a,b,c]=T[k];for(let d=1;d<=H;d++){let x=Math.abs(a-b),y=Math.abs(b-c),z=Math.abs(c-d),v=Math.abs(Math.abs(x-y)-Math.abs(y-z));if(v&&v%3===0){let j=idx(b,c,d);A[k].push([j,d]);R[j].push([k,d]);}}}
const P0=new Uint8Array(W);for(let x=0;x<W;x++){let a=x,b=W;while(b)[a,b]=[b,a%b];P0[x]=+(a===1);}
let map0=new Int32Array(N*W),states=[];
for(let t=0;t<N;t++){if(!A[t].length&&!R[t].length)continue;let [a,b,c]=T[t];for(let x=0;x<W;x++)if(P0[x]&&P0[(x+a)%W]&&P0[(x+a+b)%W]&&P0[(x+a+b+c)%W]){let s=t*W+(x+a+b+c)%W;map0[s]=states.length+1;states.push(s);}}
let edges=states.map(()=>[]),ind=new Uint8Array(states.length);
for(let k=0;k<states.length;k++){let s=states[k],t=Math.floor(s/W),x=s%W;for(let [tt,d] of A[t]){let v=map0[tt*W+(x+d)%W]-1;if(v>=0){edges[k].push([v,d]);ind[v]++;}}}

const p=17,M=states.length*p,valid=new Uint8Array(M),degrees=new Uint8Array(M),dist=new Uint16Array(M),Q=new Int32Array(M);let ns=0,ne=0;
for(let i=0;i<states.length;i++){let [a,b,c]=T[Math.floor(states[i]/W)];for(let r=0;r<p;r++){if(r&&((r-c)%p+p)%p&&((r-c-b)%p+p)%p&&((r-c-b-a)%p+p)%p){valid[i*p+r]=1;ns++}}}
for(let i=0;i<states.length;i++)for(let [j,d] of edges[i])for(let r=0;r<p;r++)if(valid[i*p+r]&&valid[j*p+(r+d)%p]){degrees[j*p+(r+d)%p]++;ne++}
let tail=0,max=0,arg=-1;for(let i=0;i<M;i++)if(valid[i]&&!degrees[i])Q[tail++]=i;
let count=0;for(let h=0;h<tail;h++){let u=Q[h],i=Math.floor(u/p),r=u%p;for(let [j,d] of edges[i]){let v=j*p+(r+d)%p;if(!valid[v])continue;let nd=dist[u]+1;if(nd>dist[v])dist[v]=nd;if(nd>max){max=nd;arg=v;count=1}else if(nd===max)count++;if(--degrees[v]===0)Q[tail++]=v;}}

let back=new Uint16Array(M);for(let h=tail-1;h>=0;h--){let u=Q[h],i=Math.floor(u/p),r=u%p;for(let [j,d] of edges[i]){let v=j*p+(r+d)%p;if(valid[v]&&back[u]<back[v]+1)back[u]=back[v]+1}}
let keep=[];for(let i=0;i<tail;i++)if(dist[Q[i]]+back[Q[i]]>=138)keep.push(Q[i]);

let map=new Int32Array(M).fill(-1);keep.forEach((u,i)=>map[u]=i);
let V=keep.map(u=>Math.floor(states[Math.floor(u/p)]/W)),G=keep.map(u=>{let i=Math.floor(u/p),r=u%p;return edges[i].map(([j,d])=>[map[j*p+(r+d)%p],d]).filter(([j])=>j>=0)});
let target=138;
function lift(q){let n=V.length,m=n*q,D=new Uint16Array(m),B=new Uint16Array(m),mask=T.map(([a,b,c])=>Array.from({length:q},(_,r)=>r).filter(r=>r&&((r-c)%q+q)%q&&((r-c-b)%q+q)%q&&((r-c-b-a)%q+q)%q)),mb=mask.map(a=>{let x=0n;for(let r of a)x|=1n<<BigInt(r);return x}),allowed=mask.map(a=>{let x=new Uint8Array(q);for(let r of a)x[r]=1;return x});
let max=0,nv=0,ne=0;for(let i=0;i<n;i++){let t=V[i],rs=mask[t];nv+=rs.length;for(let[j,d]of G[i])for(let r of rs){let y=(r+d)%q;if(!allowed[V[j]][y])continue;ne++;let cand=D[i*q+r]+1;if(cand>D[j*q+y])D[j*q+y]=cand;if(cand>max)max=cand}}
for(let i=n-1;i>=0;i--)for(let[j,d]of G[i])for(let r of mask[V[i]]){let y=(r+d)%q;if(!allowed[V[j]][y])continue;B[i*q+r]=Math.max(B[i*q+r],B[j*q+y]+1)}
let ids=new Int32Array(m).fill(-1),U=[];for(let i=0;i<n;i++)for(let r of mask[V[i]])if(D[i*q+r]+B[i*q+r]>=target){ids[i*q+r]=U.length;U.push(i*q+r)}
let res={q,nv,ne,max,kept:U.length};
if(U.length>2000000||U.length===0)return{...res,stop:true};
let GG=U.map(u=>{let i=Math.floor(u/q),r=u%q;return G[i].map(([j,d])=>[ids[j*q+(r+d)%q],d]).filter(([j])=>j>=0)});V=U.map(u=>V[Math.floor(u/q)]);G=GG;return res}
let result=[];for(let q of [19,23,29,31,37,41,43,47,53]){let r=lift(q);result.push(r);if(r.stop)break;}return result

}
console.log(run());
let prime=x=>{if(x<2)return false;for(let j=2;j*j<=x;j++)if(x%j===0)return false;return true};
let P=[];for(let x=3;x<5000;x+=2)if(prime(x))P.push(x);
let early=0;for(let i=0;P[i]<=53;i++){let run=0;for(let j=i;j+4<P.length;j++){let g=P.slice(j,j+5).slice(1).map((x,k)=>(x-P[j+k])/2);if(Math.max(...g)>13)break;for(let k=0;k<3;k++)g=g.slice(1).map((x,k)=>Math.abs(x-g[k]));if(!g[0]||g[0]%3)break;run++;}early=Math.max(early,run);}
if(early>159)throw Error("early boundary");console.log({early});
```

# Cap thirteen exact all-prime-admissible ceiling 159, unique up to reversal

**PROVED finite exact, Dec 22.** The upper bound [159 from the 53-wheel](littlewood-gilbreath-cap-thirteen-wheel-recurrence-extinction-and-159-fence.md) is attained by an all-prime-admissible half-gap word. There are exactly two such extremal words, reversals of one another. This is an unconditional upper bound on actual consecutive prime runs and a sharp bound on the full admissibility model, not a claim of actual attainment without Dickson.

Raise the safe trim threshold in the prior computation to 159. At the last prime 53 there are only 1614 kept states and eleven roots (longest prefix cost 0, suffix 159). Each edge in a maximum path increases the prefix cost by exactly one. The reverse recurrence counts precisely 16 marked paths; enumerate all 16 and deduplicate their raw half-gap lists, leaving ten words. Test their entire offset sets against every odd prime <=163: only two words survive. Larger primes cannot be covered by 163 distinct offsets. Reversal preserves admissibility and third-difference positivity, so these two are a single reversal orbit.

One extremal word is:
```
9,13,9,8,1,11,1,2,3,13,9,2,1,5,9,10,9,5,1,8,1,11,1,5,12,13,12,5,1,11,10,11,7,11,1,11,7,3,2,3,13,9,8,7,11,1,11,7,6,5,1,5,4,5,9,13,12,2,6,13,12,2,6,7,8,1,5,1,2,3,7,11,4,11,10,9,2,6,10,9,8,1,5,9,10,11,1,11,7,3,2,3,7,11,1,11,7,3,2,1,11,1,2,1,11,1,8,1,11,7,8,7,11,1,8,1,11,1,2,6,10,9,2,9,10,9,5,1,11,10,9,2,9,10,9,2,9,10,9,2,9,10,11,7,3,2,1,11,4,11,1,2,3,7,11,4,11,12,13,9,5,12
```
162 half-gaps, total normalized span 1071; third row has 100 threes, 42 sixes, 17 nines. Among the omitted residues, exactly one each remains at 3,5,7,11,13,17,19,23,29,31,37,41,47,61; at 43,53,59 there are two. The independent direct residue scan verifies every prime through 163. For actual prime starts <=53 the exact small boundary scan gives max0 (extending the scan through149 gives max1, first at113); outside that boundary every prime must avoid zero at each wheel prime. Conditional on Dickson, a consecutive-prime occurrence can be forced by assigning a distinct fresh prime larger than twice the span to every intervening omitted odd site and using CRT, which preserves admissibility of the marked forms. No unconditional occurrence asserted.

The graph potential b(v) is the least nonnegative integer satisfying b(u)>=1+b(v) on every arc of the DAG. Thus its maximum is the optimal telescoping finite certificate, dual in spirit to Kaczynski's [bounded reverse-transport potential](https://github.com/eliottcassidy2000/math/commit/d68891511a2fcac26465c8bbd9fb5482fd0bb5dd). In the prime wheel, the first 17-lift kills the entire recurrent core, then both-ended pruning lowers the state cost, and at the sharp maximum the potential equality edges recover the tiny physical word bank. The older [finite Sidon automaton](../05-knowledge/results/lagrange_erdos41_finite_sidon_prefix_linear_state_cost_20261210.md), [November word-law Markov states](../05-knowledge/results/word_law_markov_20261109/audit/aud_markov_states.py), and [May metagraph SCC/summand decomposition](../07-reflections/metagraph-summand-recursive.md) explain the distinction between core, tails, and physical accepting paths. No global Gilbreath proof.

### Replay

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
let keep=[];for(let i=0;i<tail;i++)if(dist[Q[i]]+back[Q[i]]>=159)keep.push(Q[i]);

let map=new Int32Array(M).fill(-1);keep.forEach((u,i)=>map[u]=i);
let V=keep.map(u=>Math.floor(states[Math.floor(u/p)]/W)),G=keep.map(u=>{let i=Math.floor(u/p),r=u%p;return edges[i].map(([j,d])=>[map[j*p+(r+d)%p],d]).filter(([j])=>j>=0)});
let target=159;
function lift(q){let n=V.length,m=n*q,D=new Uint16Array(m),B=new Uint16Array(m),mask=T.map(([a,b,c])=>Array.from({length:q},(_,r)=>r).filter(r=>r&&((r-c)%q+q)%q&&((r-c-b)%q+q)%q&&((r-c-b-a)%q+q)%q)),mb=mask.map(a=>{let x=0n;for(let r of a)x|=1n<<BigInt(r);return x}),allowed=mask.map(a=>{let x=new Uint8Array(q);for(let r of a)x[r]=1;return x});
let max=0,nv=0,ne=0;for(let i=0;i<n;i++){let t=V[i],rs=mask[t];nv+=rs.length;for(let[j,d]of G[i])for(let r of rs){let y=(r+d)%q;if(!allowed[V[j]][y])continue;ne++;let cand=D[i*q+r]+1;if(cand>D[j*q+y])D[j*q+y]=cand;if(cand>max)max=cand}}
for(let i=n-1;i>=0;i--)for(let[j,d]of G[i])for(let r of mask[V[i]]){let y=(r+d)%q;if(!allowed[V[j]][y])continue;B[i*q+r]=Math.max(B[i*q+r],B[j*q+y]+1)}
let ids=new Int32Array(m).fill(-1),U=[];for(let i=0;i<n;i++)for(let r of mask[V[i]])if(D[i*q+r]+B[i*q+r]>=target){ids[i*q+r]=U.length;U.push(i*q+r)}
let res={q,nv,ne,max,kept:U.length};
if(max>=target&&q>=53){let rv=G.map(()=>[]);for(let i=0;i<n;i++)for(let[j,d]of G[i])rv[j].push([i,d]);let u=D.indexOf(max),i=Math.floor(u/q),r=u%q,seq=[];for(let k=max;k>0;k--){let prev=rv[i].find(([j,d])=>{let y=(r-d+q)%q;return allowed[V[j]][y]&&D[j*q+y]===k-1});if(!prev)throw Error("recon");let[j,d]=prev;seq.push(d);r=(r-d+q)%q;i=j;}let word=T[V[i]].concat(seq.reverse()),off=[0];for(let d of word)off.push(off.at(-1)+d);let bad=[];for(let p=3;p<=off.length;p+=2){let ok=true;for(let j=2;j*j<=p;j++)if(p%j===0){ok=false;break}if(ok&&new Set(off.map(z=>z%p)).size===p)bad.push(p)}res.bad=bad;if(!bad.length){res.word=word;
function prime(z){for(let i=2;i*i<=z;i++)if(z%i===0)return false;return true;}
let counts=0,raw=new Set(),validRaw=new Set(),path=[],marked=0n;
let ways=new Array(U.length).fill(0n);for(let k=U.length-1;k>=0;k--){let u=U[k],i=Math.floor(u/q),r=u%q;if(B[u]===0){ways[k]=1n;continue;}for(let[j,d]of G[i]){let v=j*q+(r+d)%q,z=ids[v];if(z>=0&&D[v]===D[u]+1)ways[k]+=ways[z];}}
let roots=U.filter(u=>D[u]===0&&B[u]===max);for(let u of roots)marked+=ways[ids[u]];
function dfs(u){let i=Math.floor(u/q),r=u%q;if(D[u]===max){counts++;let key=path.join(",");raw.add(key);let off=[0];for(let d of path)off.push(off.at(-1)+d);let ok=true;for(let p=3;p<=off.length;p+=2)if(prime(p)&&new Set(off.map(z=>z%p)).size===p){ok=false;break}if(ok)validRaw.add(key);return;}for(let[j,d]of G[i]){let v=j*q+(r+d)%q,z=ids[v];if(z>=0&&D[v]===D[u]+1&&ways[z]>0n){path.push(d);dfs(v);path.pop();}}}
if(marked<=2000000n){for(let u of roots){path=T[V[Math.floor(u/q)]].slice();dfs(u)}}res.marked=String(marked);res.enumerated=counts;res.raw=raw.size;res.allAdmissible=validRaw.size;res.roots=roots.length;return{...res,stop:true,exact:true}}}
if(U.length>2000000||U.length===0)return{...res,stop:true};
let GG=U.map(u=>{let i=Math.floor(u/q),r=u%q;return G[i].map(([j,d])=>[ids[j*q+(r+d)%q],d]).filter(([j])=>j>=0)});V=U.map(u=>V[Math.floor(u/q)]);G=GG;return res}
let result=[];for(let q of [19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163]){let r=lift(q);result.push(r);if(r.stop)break;}return result

}
const r=run().at(-1);
if(r.max!==159||r.marked!=="16"||r.raw!==10||r.allAdmissible!==2||r.bad.length)throw Error("census");
console.log(r);
```

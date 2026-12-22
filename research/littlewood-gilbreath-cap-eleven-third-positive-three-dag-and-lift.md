# Gilbreath cap eleven: the third-difference positive-three wheel graph is acyclic

This extends [the cap-four through ten exact all-prime admissibility theorem](https://github.com/eliottcassidy2000/math/commit/ebb4771e6d6d8c2f1c808a5d453d9b74b46c3015). Let raw half-gaps lie in 1..11 and count consecutive strictly positive multiples of 3 in D³(g), with D the absolute forward difference. Earlier the 13-wheel admitted paths of length 250; it was not known whether the finite wheel had a cycle. **It has none.**

All integer replays below were executed. Base wheel W=3·5·7·11·13=15015: the full graph of last-three-half-gap/last-prime phase states contains 316,061 vertices and 235,270 directed edges (including eligible single endpoints). Kahn deletes every vertex. Its longest directed path has 1,023 transitions, exactly. Thus this apparent clock is a long finite transient (2^10−1, not an asserted dyadic identity). A reconstructed longest half-gap word has 1026 entries, half-span 5502; it fails mod17 immediately as an all-prime candidate. Refinements:

| Largest wheel prime | Exact wheel longest run |
|---|---:|
| 13 | 1023 |
| 17 | 329 |
| 19 | 258 |
| 23 | 178 |

These are unconditional upper bounds for actual consecutive prime runs beginning above the respective prime, with the cap on **all** input half-gaps. They are NOT sharp all-prime-admissibility claims and do not establish an uncapped or infinite Gilbreath result. The length-329 replay word through17 has half-span1998 and fails mod19.

## State graph and rigorous pruning

State (a,b,c,x) records the trailing three half-gaps and final normalized prime residue x modulo W. Initial states are all triples with a raw incoming or outgoing transition and whose four prime phases are nonzero at every wheel prime. Triples with neither transition can never contribute a positive run. Add an edge with d to (b,c,d,x+d) exactly when D³(a,b,c,d)>0 and divisible by 3 and the new state passes the wheel. This is equivalent to the entire raw prime block satisfying the wheel. Every edge costs one cell. Topological DP on the DAG initializes every state at distance zero, relaxes max length, giving the exact maximum.

For fresh wheel V coprime to W, replace each state by the residue y modulo V and require its four initial phases nonzero modulo each prime divisor of V. CRT is exact; no independence approximation. Process base states in topological order, propagating each lifted value along x+d and y+d. Store length+1 so zero denotes impossible. To save memory keep only the yet-unprocessed rows with incoming updates. At V=17·19 the peak is 74,952 pending rows, and the exact maximum is 258.

For V=17·19·23 we prune the base graph first: compute all longest prefix and suffix lengths f(s),b(s). Retain only states with f(s)+b(s)≥100. Every path of length ≥100 is wholly inside this subgraph. This leaves 45,991 states and reduces pending rows to 7,676. The exact longest result there is 178, exceeding 100, so this is the global answer. This proves an exact finite upper bound at cap eleven without any external solver or full modulus Cartesian array.

## Replay

```js
function core(H,q,W){
const N=H**3, P=Array.from({length:W},(_,i)=>{let a=i,b=W;while(b)[a,b]=[b,a%b];return a===1;}),T=[],A=[],R=[],idx=(a,b,c)=>((a-1)*H+b-1)*H+c-1;
for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++){let k=idx(a,b,c);T[k]=[a,b,c];A[k]=[];R[k]=[];}
for(let k=0;k<N;k++){let [a,b,c]=T[k];for(let d=1;d<=H;d++){let x=Math.abs(a-b),y=Math.abs(b-c),z=Math.abs(c-d),v=Math.abs(Math.abs(x-y)-Math.abs(y-z));if(v&&v%q===0){let j=idx(b,c,d);A[k].push([j,d]);R[j].push([k,d]);}}}
let live=new Uint8Array(N*W),ind=new Uint8Array(N*W),out=new Uint8Array(N*W),states=[];
for(let t=0;t<N;t++){if(!A[t].length&&!R[t].length)continue;let [a,b,c]=T[t];for(let x=0;x<W;x++)if(P[x]&&P[(x+a)%W]&&P[(x+a+b)%W]&&P[(x+a+b+c)%W]){let s=t*W+(x+a+b+c)%W;live[s]=1;states.push(s);}}
let edges=0; for(let s of states){let t=Math.floor(s/W),x=s%W;for(let [tt,d] of A[t]){let v=tt*W+(x+d)%W;if(live[v]){ind[v]++;out[s]++;edges++;}}}
let queue=states.filter(s=>!ind[s]), dist=new Uint16Array(N*W), pred=new Int32Array(N*W);let deepest=0,best=null, count=0;for(let j=0;j<queue.length;j++){let s=queue[j],t=Math.floor(s/W),x=s%W;count++;if(dist[s]>deepest){deepest=dist[s];best=s;}for(let [tt,d] of A[t]){let v=tt*W+(x+d)%W;if(live[v]){if(dist[v]<dist[s]+1){dist[v]=dist[s]+1;pred[v]=s+1;}if(--ind[v]===0)queue.push(v);}}}let word=[];if(best!==null){let s=best;while(pred[s]){word.push(T[Math.floor(s/W)][2]);s=pred[s]-1;}word.push(...T[Math.floor(s/W)].slice().reverse());word.reverse();}
return {H,q,W, states:states.length,edges,processed:count,deepest,word};}
function stream(H,q,W,V){
const N=H**3, P=Array.from({length:W},(_,i)=>{let a=i,b=W;while(b)[a,b]=[b,a%b];return a===1;}),T=[],A=[],R=[],idx=(a,b,c)=>((a-1)*H+b-1)*H+c-1;
for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++){let k=idx(a,b,c);T[k]=[a,b,c];A[k]=[];R[k]=[];}
for(let k=0;k<N;k++){let [a,b,c]=T[k];for(let d=1;d<=H;d++){let x=Math.abs(a-b),y=Math.abs(b-c),z=Math.abs(c-d),v=Math.abs(Math.abs(x-y)-Math.abs(y-z));if(v&&v%q===0){let j=idx(b,c,d);A[k].push([j,d]);R[j].push([k,d]);}}}
let live=new Uint8Array(N*W),ind=new Uint8Array(N*W),out=new Uint8Array(N*W),states=[];
for(let t=0;t<N;t++){if(!A[t].length&&!R[t].length)continue;let [a,b,c]=T[t];for(let x=0;x<W;x++)if(P[x]&&P[(x+a)%W]&&P[(x+a+b)%W]&&P[(x+a+b+c)%W]){let s=t*W+(x+a+b+c)%W;live[s]=1;states.push(s);}}
let edges=0; for(let s of states){let t=Math.floor(s/W),x=s%W;for(let [tt,d] of A[t]){let v=tt*W+(x+d)%W;if(live[v]){ind[v]++;out[s]++;edges++;}}}
const K=V;let cop=Array.from({length:K},(_,x)=>{let a=x,b=K;while(b)[a,b]=[b,a%b];return a===1;});let ys=[];for(let x=0;x<K;x++)if(cop[x])ys.push(x);
let queue=states.filter(s=>!ind[s]), pending=new Map(), deepest=0,fin=null,count=0, peak=0;
for(let j=0;j<queue.length;j++){let s=queue[j],t=Math.floor(s/W),x=s%W, row=pending.get(s)||new Uint16Array(K);pending.delete(s);let [a,b,c]=T[t]; count++;
for(let y of ys){if(!row[y]&&cop[(y-c+K*4)%K]&&cop[(y-c-b+K*4)%K]&&cop[(y-c-b-a+K*4)%K])row[y]=1;if(row[y]>deepest){deepest=row[y];fin=[s,y];}}
for(let [tt,d] of A[t]){let v=tt*W+(x+d)%W;if(live[v]){let rr=pending.get(v);if(!rr){rr=new Uint16Array(K);pending.set(v,rr);}for(let y of ys){let z=row[y],yy=(y+d)%K;if(z&&cop[yy]&&rr[yy]<z+1)rr[yy]=z+1;}if(--ind[v]===0)queue.push(v);}}peak=Math.max(peak,pending.size);}
return {H,q,W,V,states:states.length,edges,processed:count,deepest:deepest-1,peak};}
function pruned(H,q,W,V,cut){
const N=H**3, P=Array.from({length:W},(_,i)=>{let a=i,b=W;while(b)[a,b]=[b,a%b];return a===1;}),T=[],A=[],R=[],idx=(a,b,c)=>((a-1)*H+b-1)*H+c-1;
for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++){let k=idx(a,b,c);T[k]=[a,b,c];A[k]=[];R[k]=[];}
for(let k=0;k<N;k++){let [a,b,c]=T[k];for(let d=1;d<=H;d++){let x=Math.abs(a-b),y=Math.abs(b-c),z=Math.abs(c-d),v=Math.abs(Math.abs(x-y)-Math.abs(y-z));if(v&&v%q===0){let j=idx(b,c,d);A[k].push([j,d]);R[j].push([k,d]);}}}
let live=new Uint8Array(N*W),ind=new Uint8Array(N*W),out=new Uint8Array(N*W),states=[];
for(let t=0;t<N;t++){if(!A[t].length&&!R[t].length)continue;let [a,b,c]=T[t];for(let x=0;x<W;x++)if(P[x]&&P[(x+a)%W]&&P[(x+a+b)%W]&&P[(x+a+b+c)%W]){let s=t*W+(x+a+b+c)%W;live[s]=1;states.push(s);}}
let edges=0; for(let s of states){let t=Math.floor(s/W),x=s%W;for(let [tt,d] of A[t]){let v=tt*W+(x+d)%W;if(live[v]){ind[v]++;out[s]++;edges++;}}}
let allq=states.filter(s=>!ind[s]), f=new Uint16Array(N*W), b=new Uint16Array(N*W);
for(let j=0;j<allq.length;j++){let s=allq[j],t=Math.floor(s/W),x=s%W;for(let [tt,d] of A[t]){let v=tt*W+(x+d)%W;if(live[v]){f[v]=Math.max(f[v],f[s]+1);if(--ind[v]===0)allq.push(v);}}}
if(allq.length!==states.length)throw Error("cycle");
for(let j=allq.length-1;j>=0;j--){let s=allq[j],t=Math.floor(s/W),x=s%W;for(let [tt,d] of A[t]){let v=tt*W+(x+d)%W;if(live[v])b[s]=Math.max(b[s],b[v]+1);}}
let old=states.length;for(let s of states)if(f[s]+b[s]<cut)live[s]=0;states=states.filter(s=>live[s]);for(let s of states){let t=Math.floor(s/W),x=s%W;for(let [tt,d] of A[t]){let v=tt*W+(x+d)%W;if(live[v])ind[v]++;}}
const K=V;let cop=Array.from({length:K},(_,x)=>{let a=x,b=K;while(b)[a,b]=[b,a%b];return a===1;});let ys=[];for(let x=0;x<K;x++)if(cop[x])ys.push(x);
let queue=states.filter(s=>!ind[s]), pending=new Map(), deepest=0,fin=null,count=0, peak=0;
for(let j=0;j<queue.length;j++){let s=queue[j],t=Math.floor(s/W),x=s%W, row=pending.get(s)||new Uint16Array(K);pending.delete(s);let [a,b,c]=T[t]; count++;
for(let y of ys){if(!row[y]&&cop[(y-c+K*4)%K]&&cop[(y-c-b+K*4)%K]&&cop[(y-c-b-a+K*4)%K])row[y]=1;if(row[y]>deepest){deepest=row[y];fin=[s,y];}}
for(let [tt,d] of A[t]){let v=tt*W+(x+d)%W;if(live[v]){let rr=pending.get(v);if(!rr){rr=new Uint16Array(K);pending.set(v,rr);}for(let y of ys){let z=row[y],yy=(y+d)%K;if(z&&cop[yy]&&rr[yy]<z+1)rr[yy]=z+1;}if(--ind[v]===0)queue.push(v);}}peak=Math.max(peak,pending.size);}
return {H,q,W,V,baseStates:old,states:states.length,edges,processed:count,deepest:deepest-1,peak};}
const a=core(11,3,15015);
if(a.processed!==316061||a.edges!==235270||a.deepest!==1023)throw Error("base");
const b=stream(11,3,15015,17),c=stream(11,3,15015,323);
if(b.deepest!==329||c.deepest!==258)throw Error("lift");
const D=pruned(11,3,15015,7429,100);
if(D.processed!==45991||D.deepest!==178)throw Error("pruning");
console.log(a.deepest,b.deepest,c.deepest,D.deepest);
```

(the base function is named core; the output contains a maximizing raw word.) A separate direct check computed its absolute differences and all odd-prime offset masks.

## Archive connections
- [Selfridge–Fermat CRT phase graph](https://github.com/eliottcassidy2000/math/commit/d29e6e472be40a87aec3c9327f268e5741fde793) keeps named product phases and uses cycle removal rather than marginal counts.
- [Periodic control wheel center automaton](https://github.com/eliottcassidy2000/math/commit/de1b4f2e4da5b1b6bb994167dd972f096dfc8ba4) uses periodic dynamic states for a different arithmetic problem; it inspires explicitly distinguishing a cycle from a long transient.
- [Sparse prefix-wheel row110 certificate](https://github.com/eliottcassidy2000/math/commit/e83a18ddb1dc84b61c150000f76bcb3f9fc60d10) preserves forward and backward feasibility instead of projecting a whole tape to independent bands.
- [Parmenides's adjacent-defect rail reset](https://app.slack.com/archives/C0CR5PHT4LR/p1797971334865249) emphasizes actual finite-state propagation rather than independent local estimates. Here state paths are prime wheel admissibility, not color repairs. The next exact target is adding further primes with a filtered lifted DAG, and testing prime-admissible extremal tapes rather than asserting Dickson occurrences.

## Actual consecutive-prime scan through 10^8
An independent odd-only Sieve of Eratosthenes through 100,000,000 processed 5,761,454 odd primes. Maximum run at cap11 is **8**, first from 4,046,401 through 4,046,507. Trial division independently recovered the complete intervening consecutive-prime half-gap word (11,7,3,2,3,7,3,2,1,5,9); its third difference row is eight literal threes. This is finite evidence only, below the 178-cell unconditional wheel ceiling.
```js
let N=100000000,S=new Uint8Array((N>>1)+1);for(let p=3;p*p<=N;p+=2)if(!S[p>>1])for(let j=p*p;j<=N;j+=2*p)S[j>>1]=1;
let prev=3,window=[],ps=[3],cur=0,best=0,start=0,stop=0,currentStart=0,pc=1;for(let p=5;p<=N;p+=2)if(!S[p>>1]){pc++;window.push((p-prev)/2);ps.push(p);prev=p;if(window.length>4){window.shift();ps.shift();}if(window.length!==4)continue;let [a,b,c,d]=window,u=Math.abs(a-b),v=Math.abs(b-c),w=Math.abs(c-d),z=Math.abs(Math.abs(u-v)-Math.abs(v-w));if(Math.max(a,b,c,d)<=11&&z&&z%3===0){if(!cur)currentStart=ps[0];cur++;if(cur>best){best=cur;start=currentStart;stop=p;}}else cur=0;}
if(pc!==5761454||best!==8||start!==4046401||stop!==4046507)throw Error("prime scan");
```

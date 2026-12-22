# Cap-eleven Gilbreath: 135 all-prime-admissible cells, 159 upper bound

Extends [Hardy's 13-wheel acyclicity and 23-wheel ceiling 178](https://github.com/eliottcassidy2000/math/commit/eb9e3d37f9eb55d43e052f8adfce0a65b10686ff). For raw half-gaps in 1..11, consider a consecutive run of strictly positive multiples of 3 in the third absolute-difference row.

**New bracket: 135 <= L_admissible <= 159.** The lower endpoint is a single explicitly all-prime-admissible finite tape, not an observed prime run. The upper endpoint applies unconditionally to actual consecutive primes beginning beyond 59. The witness has 138 raw half-gaps, 139 marked sites, half-span 960, and its 135 third differences consist of 87 threes, 37 sixes, 11 nines. The tape is:
```
10,3,2,6,10,11,1,5,4,11,7,3,2,3,7,11,1,8,1,11,10,9,5,9,10,11,4,8,4,11,10,9,5,1,8,1,11,10,9,5,9,10,9,2,9,10,11,4,11,1,2,3,7,11,1,11,7,8,7,11,7,8,1,8,7,8,1,11,10,9,5,9,10,11,1,11,7,3,2,1,11,1,8,1,5,9,10,9,5,1,11,10,11,7,11,1,11,7,11,1,11,10,9,5,9,10,9,5,1,11,1,5,4,11,7,11,10,9,2,6,10,9,8,1,11,1,5,4,11,7,11,10,9,2,6,10,9,8
```
For each odd prime p<=139 there is a missed offset class, in particular exactly one at every odd prime through 53. A direct replay computes the complete missing-class sets below. For larger primes the 139 sites cannot cover them; all actual offsets are twice the displayed partial sums, so odd-prime admissibility is unchanged and parity is automatic. This proves *all-wheel* lower bound 135. By contrast Hardy's actual-prime scan through 100 million observes only eight. Existence of an admissible tape is not existence of a consecutive-prime run.

An optional adjacency-side construction: choose the missed classes listed below by greedy coverage of all unmarked integer half-offsets from 0 to 960. Exactly 66 unmarked slots remain (corrected count; the explicit list below was already correct). Assign each remaining slot h a distinct new guard prime >1920 and force the start to be congruent to -2h modulo that prime; it cannot then kill a marked slot. Together with choosing start odd and the indicated missed class at all primes <=139, CRT gives a progression on which every unmarked slot is forced composite (for sufficiently large starts) and all marked forms are admissible. Dickson's conjecture for those linear forms would imply infinitely many actual consecutive-prime realizations. This is explicitly conditional, not a prime-occurrence proof.
```
[[3,2,320],[5,4,128],[7,4,72],[11,5,40],[13,12,31],[17,16,18],[19,7,19],[23,18,14],[29,4,10],[31,29,7],[37,29,7],[41,33,4],[43,33,9],[47,6,6],[53,36,7],[59,35,4],[61,6,4],[67,28,4],[71,5,4],[73,26,4],[79,22,5],[83,33,3],[89,23,5],[97,16,3],[101,1,3],[103,88,4],[107,25,3],[109,29,3],[113,26,4],[127,7,2],[131,41,3],[137,20,3],[139,37,3]]
remaining: 3,30,40,55,57,58,61,72,108,111,145,163,166,190,196,211,213,226,240,255,268,283,300,310,321,328,336,351,358,408,421,447,457,471,477,483,490,498,546,580,582,583,630,637,657,660,661,666,673,702,723,741,757,793,796,810,813,825,826,840,876,882,898,931,945,955
```

## Exact upper-bound algorithm and replay

Build the same base 13-wheel DAG W=15015, preserving state (last three half-gaps, final normalized prime residue). I independently recovered 316,061 states, 235,270 edges and longest 1023. For a target length 160 retain states whose longest prefix plus longest suffix is >=160; exactly 43,633 remain. Any length-160 path necessarily lies entirely there. Group all possible base phases for a given raw triple so the same raw path is not re-enumerated for each phase.

For every other prime keep a mask M of allowed **current endpoint** normalized prime residues; initial mask removes 0,c,b+c,a+b+c modulo p. Extending by d rotates M by d and clears residue zero. A word survives the wheel iff these masks and its base state set all remain nonempty (CRT across distinct primes). We search p=17,19,23,29,31,37,41,43,47,53,59. Independently precompute reverse suffix upper bounds for the lifted pairs (17,19),(23,29),(19,23). For any state, at least one CRT phase in each pair of current masks must allow the required remaining length. This is a relaxation, used only to prune. It never certifies a path that has not passed all residue masks. Each step increases length and raw state transitions form the base DAG, so the DFS is complete for the target. It finished all 133 possible initial triples, examined 1,927,670 recursive nodes, and found no length-160 run. Thus length <=159. The search for maximum all-prime admissible tape, distinct from this complete upper test, was stopped early at the verified tape above: do not claim 135 is exact. All longer prefixes are still an open finite search.

```js
const H=11,W=15015,N=H**3,idx=(a,b,c)=>((a-1)*H+b-1)*H+c-1,T=[],A=[],R=[];
for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++){T.push([a,b,c]);A.push([]);R.push([]);}
for(let k=0;k<N;k++){let [a,b,c]=T[k];for(let d=1;d<=H;d++){let x=Math.abs(a-b),y=Math.abs(b-c),z=Math.abs(c-d),v=Math.abs(Math.abs(x-y)-Math.abs(y-z));if(v&&v%3===0){let j=idx(b,c,d);A[k].push([j,d]);R[j].push([k,d]);}}}
const P0=new Uint8Array(W);for(let x=0;x<W;x++){let a=x,b=W;while(b)[a,b]=[b,a%b];P0[x]=+(a===1);}
let map0=new Int32Array(N*W),states=[];
for(let t=0;t<N;t++){if(!A[t].length&&!R[t].length)continue;let [a,b,c]=T[t];for(let x=0;x<W;x++)if(P0[x]&&P0[(x+a)%W]&&P0[(x+a+b)%W]&&P0[(x+a+b+c)%W]){let s=t*W+(x+a+b+c)%W;map0[s]=states.length+1;states.push(s);}}
let edges=states.map(()=>[]),ind=new Uint8Array(states.length);
for(let k=0;k<states.length;k++){let s=states[k],t=Math.floor(s/W),x=s%W;for(let [tt,d] of A[t]){let v=map0[tt*W+(x+d)%W]-1;if(v>=0){edges[k].push([v,d]);ind[v]++;}}}
let Q=states.map((_,i)=>i).filter(i=>!ind[i]);for(let h=0;h<Q.length;h++)for(let [v] of edges[Q[h]])if(--ind[v]===0)Q.push(v);
if(Q.length!==316061||edges.reduce((n,x)=>n+x.length,0)!==235270)throw Error("base");
let b=new Uint16Array(Q.length);for(let i=Q.length-1;i>=0;i--)for(let [v] of edges[Q[i]])b[Q[i]]=Math.max(b[Q[i]],1+b[v]);
if(b.reduce((a,v)=>Math.max(a,v),0)!==1023)throw Error("suffix");
let target=160,sort=states.map((_,i)=>i).sort((i,j)=>b[j]-b[i]),f=new Uint16Array(states.length);for(let s of sort)for(let [v] of edges[s])f[v]=Math.max(f[v],f[s]+1);let keep=sort.filter(i=>f[i]+b[i]>=target),map=new Int32Array(states.length);for(let i=0;i<keep.length;i++)map[keep[i]]=i+1;
let ps=[17,19,23,29,31,37,41,43,47,53,59],mask=ps.map((p,k)=>k<5?2**p-1:(1n<<BigInt(p))-1n);let init=T.map(([a,b,c])=>ps.map((p,k)=>k<5?mask[k]&~1&~(1<<(c%p))&~(1<<((b+c)%p))&~(1<<((a+b+c)%p)):mask[k]&~1n&~(1n<<BigInt(c%p))&~(1n<<BigInt((b+c)%p))&~(1n<<BigInt((a+b+c)%p))));
let E=keep.map(s=>edges[s].filter(([v])=>map[v]).map(([v,d])=>[map[v]-1,d])),B=keep.map(s=>b[s]),tr=keep.map(s=>Math.floor(states[s]/W));
function pairBound(p,q){let K=p*q,A=new Uint16Array(keep.length*K),ys=Array.from({length:K},(_,i)=>i).filter(i=>i%p&&i%q),shift=Array.from({length:12},(_,d)=>ys.map(y=>(y+d)%K));for(let s=keep.length-1;s>=0;s--){let off=s*K;for(let [v,d] of E[s]){let oo=v*K,sh=shift[d];for(let j=0;j<ys.length;j++){let yy=sh[j];if(yy%p&&yy%q){let i=off+ys[j],z=A[oo+yy]+1;if(A[i]<z)A[i]=z;}}}}let crt=Array.from({length:p},()=>Array(q).fill(0));for(let y=0;y<K;y++)crt[y%p][y%q]=y;return {K,A,crt};}
let pairs=[[0,1],[2,3],[1,2]],P=pairs.map(([i,j])=>pairBound(ps[i],ps[j]));
function possible(s,M,need){if(B[s]<need)return false;for(let z=0;z<P.length;z++){let [i,j]=pairs[z],{K,A,crt}=P[z],off=s*K,m=M[i],n=M[j],ok=false;while(m&&!ok){let l=m&-m,a=31-Math.clz32(l);m^=l;let r=n;while(r){let k=r&-r,v=31-Math.clz32(k);r^=k;if(A[off+crt[a][v]]>=need){ok=true;break;}}}if(!ok)return false;}return true;}
let start=Array.from({length:T.length},()=>[]);for(let i=0;i<keep.length;i++)if(B[i]>=target)start[tr[i]].push(i);
let nodes=0;
function dfs(S,M,l){nodes++;if(l===target)throw Error("target survives");let ss=Array(12).fill(null);for(let s of S){if(!possible(s,M,target-l))continue;for(let [v,d] of E[s])if(l+1+B[v]>=target){if(!ss[d])ss[d]=[];ss[d].push(v);}}for(let d=1;d<=11;d++){if(!ss[d])continue;let N=[];for(let k=0;k<ps.length;k++){let p=ps[k],m=M[k],z=k<5?((((m<<d)|(m>>>(p-d)))&mask[k])&~1):(((m<<BigInt(d))|(m>>BigInt(p-d)))&mask[k]&~1n);if(!z)break;N.push(z);}if(N.length===ps.length)dfs(ss[d],N,l+1);}}
let order=start.map((a,i)=>[i,a.reduce((x,j)=>Math.max(x,B[j]),0)]).filter(x=>x[1]>=target).sort((a,b)=>b[1]-a[1]);for(let [i,m] of order)dfs(start[i],init[i],0);
console.log({kept:keep.length,initialTriples:order.length,nodes});
if(keep.length!==43633||order.length!==133||nodes!==1927670)throw Error("replay");
const witness=[10,3,2,6,10,11,1,5,4,11,7,3,2,3,7,11,1,8,1,11,10,9,5,9,10,11,4,8,4,11,10,9,5,1,8,1,11,10,9,5,9,10,9,2,9,10,11,4,11,1,2,3,7,11,1,11,7,8,7,11,7,8,1,8,7,8,1,11,10,9,5,9,10,11,1,11,7,3,2,1,11,1,8,1,5,9,10,9,5,1,11,10,11,7,11,1,11,7,11,1,11,10,9,5,9,10,9,5,1,11,1,5,4,11,7,11,10,9,2,6,10,9,8,1,11,1,5,4,11,7,11,10,9,2,6,10,9,8],off=witness.reduce((a,x)=>(a.push(a.at(-1)+x),a),[0]);let row=witness.slice();for(let d=0;d<3;d++)row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));
if(row.length!==135||row.some(x=>!x||x%3))throw Error("row");
for(let p=3;p<=off.length;p+=2){let prime=true;for(let k=2;k*k<=p;k++)if(p%k===0)prime=false;if(prime&&new Set(off.map(x=>x%p)).size===p)throw Error("not admissible "+p);}
```

## Archive inputs
- [Eight-hole wheel conflict with named missed phases](https://github.com/eliottcassidy2000/abstract-structures/commit/fe2d64ad2a783e1c6b5ed20686340fcb4c549ea9): prefixes must retain the full vector of possible residues, not counts; CRT glues masks only after actual transition selection.
- [All-wheel panel obstruction classification](https://github.com/eliottcassidy2000/abstract-structures/commit/cddc82af41df3d90f5a4efa8be0ed2d84247a434): exact distinction between a surviving finite wheel and full admissibility; the 139-site threshold makes our positive witness a complete all-prime certificate.
- [Extremal wheel path and named composite blocker atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/4d86ae0e7aa56a59ae6678ac1efcf0060dca478f): prefix/suffix envelopes and exact blocked holes supply additional input beyond local caps; here the 66 guard slots isolate the remaining conditional adjacency.
Next: lower threshold 145 with the pair-suffix relaxation, or use whole triple-wheel suffix bounds. Scope remains bounded positive-third-row runs, not Gilbreath leading wall.


**Subsequent sharpening:** [Shannon's exact 31-guard cover for these fixed phases](https://github.com/eliottcassidy2000/math/commit/a610f58e2c0e7aa66704ce0a0a00953bb6fb3d9c) improves the individual-slot construction. The new [136–139 bracket](#sharpening-the-cap-eleven-bracket-to-136139) is recorded below.

## Sharpening the cap-eleven bracket to 136–139

The exact target search was rerun at 145 and 140 with the identical 59-wheel and reverse pair bounds. At target 145, 44,195 retained base states, all 133 starting triples and 7,724,022 recursive nodes gave no survivor. At target 140, 44,411 retained states, all 133 triples and 11,434,475 nodes gave NO survivor. Thus the upper bound is **139**. Reproduce by replacing target=160 with target=140 (or 145) and the final keep/nodes assertion with the given counts; nothing else changes. The tested DFS had a clock guard but completed all starts without hitting it; the published replay has no clock guard.

Searching target136 produced a 139-half-gap tape, 140 sites, half-span 969. Direct independent replay verifies every prime <=140 has a missing class, and D³ comprises 86 threes, 38 sixes, 12 nines. Thus **136 <= maximum all-prime-admissible run <=139**. These are admissibility bounds only; actual prime-run upper is 139 above 59, lower not unconditional.
```
9,10,11,1,8,1,11,1,5,4,11,7,3,2,3,7,11,1,8,1,11,10,9,5,9,10,11,4,8,4,11,10,9,5,1,8,1,11,10,9,5,9,10,9,2,9,10,11,4,11,1,2,3,7,11,1,11,7,8,7,11,7,8,1,8,7,8,1,11,10,9,5,9,10,11,1,11,7,3,2,1,11,1,8,1,5,9,10,9,5,1,11,10,11,7,11,1,11,7,11,1,11,10,9,5,9,10,9,5,1,11,1,5,4,11,7,11,10,9,2,6,10,9,8,1,11,1,5,4,11,7,11,10,9,2,6,10,9,8
```
The same unique missed-class rigidity holds at each odd prime 3 through53. For the witness check at the bottom of the replay substitute this tape and row.length=136. All primes greater than 140 are automatic. Neither tape is an observed prime run.

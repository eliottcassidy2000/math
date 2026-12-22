# Cap twelve exact all-prime-admissible third-row maximum remains 137

[Euclid proved cap eleven exact 137](https://github.com/eliottcassidy2000/math/commit/ac3b9efade4bd39c3663145c45dddeac9dc9b134), after our 13-wheel acyclicity and 23-wheel cap 178. Here the **half-gap cap is 12**, not ordinary prime gap cap 12. For raw half-gaps g_i∈{1,...,12}, the maximum length of a run of strictly positive multiples of 3 in D³(g) over all-prime-admissible finite words is **exactly 137**, the same as cap eleven. In particular every run in actual consecutive primes has length at most 137; actual attainment is not proved.

Lower: use Euclid's cap-eleven tape, independently reconstructed and checked (140 half-gaps, max11, span913 in half-units, 137 positive third differences, all prime phases possible). The cap-twelve lower bound is inherited, not a newly discovered tape. For actual prime starts at or below 149 direct trial division through 5000 shows the maximal qualifying run length is one (first at 113). Thus the upper bound below applies to all starts with integer half-gaps, without excluding small primes.

Upper: the W=15015 base graph at cap12 has 465356 vertices, 380128 arcs, completely acyclic and maximum path length 1023. Any length-138 counterexample must include at least one *raw gap 12*, since the cap-eleven theorem excludes all others. Compute for each state the normal longest prefix and suffix f,b, plus F,G that require at least one occurrence of 12 in the prefix/suffix inclusive of that state. Any length-138 path containing a 12 lies entirely among states satisfying
  max(F+b, f+G) >=138
(missing F,G equal -1 and ignored).
Induction along the topological order proves F/G are exact: when the current state's triple includes 12, any prefix/suffix witnesses the required hit, otherwise prepend/append along existing arcs. This leaves 54,031 base states and all 210 possible initial triples. Now do joint phase-mask search at every odd prime through 149, as in Euclid's exact method. Preserve actual compatible W-phase state sets and each extra prime's residue mask (rotate by next half-gap and remove zero). The reverse bounds from prime pairs (17,19),(23,29),(19,23),(29,31) are safe relaxations: if a true continuation exists, each projected phase pair admits one of at least the required remaining length. Store suffix lengths truncated at target 138 in one byte, which preserves all comparisons and reduces memory.

All **12,546,715** recursion nodes finished without any surviving word of length 138. Every path that contains 12 is in the retained graph and its actual phase states necessarily pass all the pruning tests. Hence no all-prime-admissible 138 run exists at cap twelve. This argument also covers actual consecutive primes beyond 149, where every marked prime must avoid zero modulo tested odd primes. The two-sided hit pruning permits extra paths without 12 in the retained graph; rejecting this larger set is safe and the previous cap-eleven theorem handles any no-12 paths outside it.

## Full replay
```js
function search(){
const H=12,W=15015,N=H**3,idx=(a,b,c)=>((a-1)*H+b-1)*H+c-1,T=[],A=[],R=[];
for(let a=1;a<=H;a++)for(let b=1;b<=H;b++)for(let c=1;c<=H;c++){T.push([a,b,c]);A.push([]);R.push([]);}
for(let k=0;k<N;k++){let [a,b,c]=T[k];for(let d=1;d<=H;d++){let x=Math.abs(a-b),y=Math.abs(b-c),z=Math.abs(c-d),v=Math.abs(Math.abs(x-y)-Math.abs(y-z));if(v&&v%3===0){let j=idx(b,c,d);A[k].push([j,d]);R[j].push([k,d]);}}}
const P0=new Uint8Array(W);for(let x=0;x<W;x++){let a=x,b=W;while(b)[a,b]=[b,a%b];P0[x]=+(a===1);}
let map0=new Int32Array(N*W),states=[];
for(let t=0;t<N;t++){if(!A[t].length&&!R[t].length)continue;let [a,b,c]=T[t];for(let x=0;x<W;x++)if(P0[x]&&P0[(x+a)%W]&&P0[(x+a+b)%W]&&P0[(x+a+b+c)%W]){let s=t*W+(x+a+b+c)%W;map0[s]=states.length+1;states.push(s);}}
let edges=states.map(()=>[]),ind=new Uint8Array(states.length);
for(let k=0;k<states.length;k++){let s=states[k],t=Math.floor(s/W),x=s%W;for(let [tt,d] of A[t]){let v=map0[tt*W+(x+d)%W]-1;if(v>=0){edges[k].push([v,d]);ind[v]++;}}}
let Q=states.map((_,i)=>i).filter(i=>!ind[i]);for(let h=0;h<Q.length;h++)for(let [v] of edges[Q[h]])if(--ind[v]===0)Q.push(v);
if(Q.length!==465356||edges.reduce((n,x)=>n+x.length,0)!==380128)throw Error('base');
let b=new Uint16Array(Q.length);for(let i=Q.length-1;i>=0;i--)for(let [v] of edges[Q[i]])b[Q[i]]=Math.max(b[Q[i]],1+b[v]);
if(b.reduce((a,v)=>Math.max(a,v),0)!==1023)throw Error("suffix");
let target=138,sort=states.map((_,i)=>i).sort((i,j)=>b[j]-b[i]),f=new Uint16Array(states.length);for(let s of sort)for(let [v] of edges[s])f[v]=Math.max(f[v],f[s]+1);let hit=states.map(s=>T[Math.floor(s/W)].includes(12)),F=new Int16Array(states.length).fill(-1),G=new Int16Array(states.length).fill(-1);for(let u of sort){if(hit[u])F[u]=f[u];for(let [v] of edges[u])if(F[u]>=0)F[v]=Math.max(F[v],F[u]+1);}for(let j=sort.length-1;j>=0;j--){let u=sort[j];if(hit[u])G[u]=b[u];for(let [v] of edges[u])if(G[v]>=0)G[u]=Math.max(G[u],G[v]+1);}let keep=sort.filter(i=>Math.max(F[i]>=0?F[i]+b[i]:-1,G[i]>=0?f[i]+G[i]:-1)>=target),map=new Int32Array(states.length);for(let i=0;i<keep.length;i++)map[keep[i]]=i+1;
let ps=[17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149],mask=ps.map((p,k)=>k<5?2**p-1:(1n<<BigInt(p))-1n);let init=T.map(([a,b,c])=>ps.map((p,k)=>k<5?mask[k]&~1&~(1<<(c%p))&~(1<<((b+c)%p))&~(1<<((a+b+c)%p)):mask[k]&~1n&~(1n<<BigInt(c%p))&~(1n<<BigInt((b+c)%p))&~(1n<<BigInt((a+b+c)%p))));
let E=keep.map(s=>edges[s].filter(([v])=>map[v]).map(([v,d])=>[map[v]-1,d])),B=keep.map(s=>b[s]),tr=keep.map(s=>Math.floor(states[s]/W));
function pairBound(p,q){let K=p*q,A=new Uint8Array(keep.length*K),ys=Array.from({length:K},(_,i)=>i).filter(i=>i%p&&i%q),shift=Array.from({length:H+1},(_,d)=>ys.map(y=>(y+d)%K));for(let s=keep.length-1;s>=0;s--){let off=s*K;for(let [v,d] of E[s]){let oo=v*K,sh=shift[d];for(let j=0;j<ys.length;j++){let yy=sh[j];if(yy%p&&yy%q){let i=off+ys[j],z=Math.min(target,A[oo+yy]+1);if(A[i]<z)A[i]=z;}}}}let crt=Array.from({length:p},()=>Array(q).fill(0));for(let y=0;y<K;y++)crt[y%p][y%q]=y;return {K,A,crt};}
let pairs=[[0,1],[2,3],[1,2],[3,4]],P=pairs.map(([i,j])=>pairBound(ps[i],ps[j]));
function possible(s,M,need){if(B[s]<need)return false;for(let z=0;z<P.length;z++){let [i,j]=pairs[z],{K,A,crt}=P[z],off=s*K,m=M[i],n=M[j],ok=false;while(m&&!ok){let l=m&-m,a=31-Math.clz32(l);m^=l;let r=n;while(r){let k=r&-r,v=31-Math.clz32(k);r^=k;if(A[off+crt[a][v]]>=need){ok=true;break;}}}if(!ok)return false;}return true;}
let start=Array.from({length:T.length},()=>[]);for(let i=0;i<keep.length;i++)if(B[i]>=target)start[tr[i]].push(i);
let nodes=0,word=[],result=null;
function dfs(S,M,l){nodes++;if(l===target){result=word.slice();throw Error("survive");}let ss=Array(H+1).fill(null);for(let s of S){if(!possible(s,M,target-l))continue;for(let [v,d] of E[s])if(l+1+B[v]>=target){if(!ss[d])ss[d]=[];ss[d].push(v);}}for(let d=1;d<=H;d++){if(!ss[d])continue;let N=[];for(let k=0;k<ps.length;k++){let p=ps[k],m=M[k],z=k<5?((((m<<d)|(m>>>(p-d)))&mask[k])&~1):(((m<<BigInt(d))|(m>>BigInt(p-d)))&mask[k]&~1n);if(!z)break;N.push(z);}if(N.length===ps.length){word.push(d);dfs(ss[d],N,l+1);word.pop();}}}
let order=start.map((a,i)=>[i,a.reduce((x,j)=>Math.max(x,B[j]),0)]).filter(x=>x[1]>=target).sort((a,b)=>b[1]-a[1]);try{for(let [i,m] of order){word=T[i].slice();dfs(start[i],init[i],0);}}catch(e){if(e.message!=="survive")throw e;}
return {kept:keep.length,initialTriples:order.length,nodes,result};
}
const r=search();if(r.kept!==54031||r.initialTriples!==210||r.nodes!==12546715||r.result!==null)throw Error("cap twelve");
const g=[10,9,5,9,10,9,2,9,10,9,5,1,11,1,2,3,7,11,10,11,1,5,4,11,7,3,2,1,11,1,2,6,10,9,2,9,10,11,1,5,4,11,7,11,4,5,1,11,4,5,4,11,1,11,7,8,7,11,1,8,1,11,10,6,2,1,11,1,2,3,7,11,4,5,1,11,4,5,4,11,4,5,1,11,10,11,4,11,10,9,5,9,10,11,4,11,10,11,4,11,7,3,2,3,7,11,4,11,1,5,1,8,7,8,1,5,9,10,11,4,11,10,9,2,9,10,9,5,1,11,4,5,4,11,1,2,3,7,11,10];
let off=[0];for(let d of g)off.push(off.at(-1)+d);
let x=g.slice();for(let j=0;j<3;j++)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));
function prime(p){if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}
if(g.length!==140||Math.max(...g)!==11||x.length!==137||x.some(z=>!z||z%3)||off.at(-1)!==913)throw Error("lower");
for(let p=3;p<=off.length;p+=2)if(prime(p)&&new Set(off.map(z=>z%p)).size===p)throw Error("admissibility");
const P=[];for(let p=3;p<=5000;p+=2)if(prime(p))P.push(p);
let best=0,at=null;for(let i=0;P[i]<=149;i++){let run=0;for(let j=i;j+4<P.length;j++){let g=P.slice(j,j+5).slice(1).map((p,k)=>(p-P[j+k])/2),d=g;for(let z=0;z<3;z++)d=d.slice(1).map((v,k)=>Math.abs(v-d[k]));if(Math.max(...g)>12||!d[0]||d[0]%3)break;run++;}if(run>best){best=run;at=P[i];}}
if(best!==1||at!==113)throw Error("early");
```

Archive splices:
- [Exact ordinary cap-12 wheel fence](https://github.com/eliottcassidy2000/math/commit/e0ce628d850ae7ee11e5f537b867cb92c6f971fa) is a different half-gap cap6 problem, uses maximal chains before high-wheel splitting, and distinguishes exact admissibility from actual occurrence.
- [Paired-zoom coarse cap12](https://github.com/eliottcassidy2000/math/commit/4b2487aec76fbc9a1e3f4eb035404b0ac80479b7) concerns exact carriers with half-gap/word alphabet distinctions, and motivates preserving the named high symbol instead of a scalar cap.
- [Ordinary cap-12 unrestricted binary reset](https://github.com/eliottcassidy2000/math/commit/0d65bac76dbbb13a574d1401cec9ddf4b7a56a4a) distinguishes the cap on source heights from binary resetting at depth. That different theorem does not imply the current depth-three run cap; a bridge to the actual left wall remains missing.

Our [cap-thirteen first 13-wheel recurrence](https://github.com/eliottcassidy2000/math/commit/71bd1319acd27c59bf2850a4f614083d3f3cca67) identifies where the acyclic technique fails. The next problem is how the cap13 cycles break when additional primes are included. The 137 plateau (caps11 and12) is now exact, not an observed numerical coincidence. No global Gilbreath proof.

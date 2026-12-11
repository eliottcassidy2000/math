# The four-killer clock law starts sharply at 43, not 900

For \(S=\{0,7,11,15\}\) in the \(N\)-clock, let \(c(N)\) be the fewest translates of \(S\) covering every position. [Euclid's correction law](https://app.slack.com/archives/C0CR5PHT4LR/p1796976951363299) is
\[
 c(N)=(5N+\delta_{N\bmod19})/19.
\]
**Its sharp eventual starting point is \(N=43\).** In particular \(c(36)=11,\ c(39)=12,\ c(42)=13\), one below the correction law at each of those lengths. This concerns the isolated four-killer requirement, not the middle bank with multiple Walsh constraints.

## The next cycle after deleting the critical orbit

Use the 15-bit register, append bit \(b=1\) freely or \(b=0\) if the old ages 6, 10, 14 include a 1. Closed walks of length \(N\) encode cyclic covers with cost the number of 1s. The period-19 critical word with five 1s is \(0000001001001001001\). Delete its 19 states. On the remaining graph the **exact** minimum cycle density is \(17/57\), attained by one simple cycle up to rotation:

```text
100100000000011011010010000011000001001011000000000110100
```

Integer potential relaxation for edge costs \(57b-17\) stabilizes after 83 rounds. Equivalently, every edge has nonnegative reduced cost; summing along a cycle proves the density lower bound. Strip sources and sinks in the tight graph and its remaining 57 vertices give the displayed cycle. There cannot be any additional tight chord within that cycle: it would yield a smaller simple cycle, whereas the coprime ratio \(17/57\) forces every tight cycle length to be a multiple of 57.

## First and last competing clocks

In the full graph give edges cost \(19b-5\), use its nonnegative reduced costs, and lift the register by length mod 19. At a fixed critical state the exact shortest return costs are

```text
0, 52, 28, 4, 56, 32, 8, 60, 36, 12, 45, 40, 16, 30, 44, 20, 15, 48, 24
```

A separate exact-length scan attains every value at length at most 36. Extra turns around the critical orbit add 19 sites at no reduced cost, so for all \(N\ge36\) the correction formula gives the least cost among walks visiting a critical state. Any such walk can be based at the fixed critical state after inserting one full turn if needed, preserving residue and reduced cost.

An avoiding walk that *strictly* improves the table must satisfy
\[
 \tfrac23 N\le 19c(N)-5N\le\delta_{N\bmod19}-19,
\]
because \(19(17/57)-5=2/3\). For \(N\ge36\) the only lengths satisfying this residue-by-residue test are 36, 39, 42, and 45. In the avoiding graph, use the second reduced cost \(57b-17\): the respective budgets for a strict improvement are 15, 21, 27, 33. For the first three there are explicit cyclic witnesses:

```text
36: 110100000000101101001000000000010110
39: 110110000000000101101101000000000010010
42: 110110000010000000001111101000000000010010
```

Their counts agree with \(\lceil17N/57\rceil\). The length-45 budget, in contrast, admits no closed walk. The replay tries the least register state on a possible walk as its start, forbids smaller states, and propagates the lowest exact-length reduced cost to each endpoint. All costs are nonnegative, so a path outside the allowed budget can safely be discarded. It visits 4,858,476 finite layer states in that final check. This proves equality at 43 and thereafter, and failure at 42 proves sharpness.

## Replay

All state updates, potentials, residue lifts and bounded return searches are integer operations.

```js

const N=1<<15,M=N-1,mask=(1<<6)|(1<<10)|(1<<14);
const word="0000001001001001001", ban=new Uint8Array(N), seq=[];
for(let i=0;i<19;i++){const x=parseInt(Array.from({length:15},(_,j)=>word[(i+j)%19]).join(""),2);ban[x]=1;seq.push(x);}
const globalBan=ban;
if(!ban[4681]||new Set(seq).size!==19)throw Error("critical labels");
function relax(p,q,rounds=400,ban=globalBan){
 let h=new Int32Array(N),z=new Int32Array(N),mn=0;
 for(let l=1;l<=rounds;l++){
  z.set(h);let change=0;
  for(let s=0;s<N;s++)if(!ban[s]){
   const a=(s<<1)&M,b=a+1;
   if(!ban[b]&&h[s]+q-p<z[b]){z[b]=h[s]+q-p;change++;}
   if((s&mask)&&!ban[a]&&h[s]-p<z[a]){z[a]=h[s]-p;change++;}
  }
  const t=h;h=z;z=t;
  if(!change)return {ok:true,l,h};
 }
 return {ok:false,mn:h.reduce((a,b)=>Math.min(a,b),0),h};
}

{

const [p,q]=[17,57],z=relax(p,q),h=z.h;
const E=Array.from({length:N},()=>[]),D=new Int32Array(N),order=[],Q=[];
for(let s=0;s<N;s++)if(!ban[s])for(let b=0;b<2;b++)if(b||s&mask){
 const v=(s<<1&M)+b;if(!ban[v]){const r=q*b-p+h[s]-h[v];if(r<0)throw Error("potential");if(!r){E[s].push([v,b]);D[v]++;}}}
for(let s=0;s<N;s++)if(!ban[s]&&!D[s])Q.push(s);
for(let i=0;i<Q.length;i++){const s=Q[i];for(const [v] of E[s])if(!--D[v])Q.push(v);}
const I=Array.from({length:N},()=>[]),outD=new Int32Array(N),q2=[];
for(let u=0;u<N;u++)if(D[u]){for(const [v] of E[u])if(D[v]){outD[u]++;I[v].push(u);}if(!outD[u])q2.push(u);}
for(let i=0;i<q2.length;i++){const u=q2[i];D[u]=0;for(const v of I[u])if(!--outD[v])q2.push(v);}
let rem=D.reduce((s,d)=>s+(d>0),0), out=[];
for(let s=0;s<N;s++)if(D[s]&&E[s].some(([v])=>D[v])){
 let at=s,path=[],cur=new Map();while(D[at]&&!cur.has(at)){
  cur.set(at,path.length);const e=E[at].find(([v])=>D[v]);if(!e)break;path.push([at,e[1]]);at=e[0];
 }
 if(cur.has(at)){out=path.slice(cur.get(at));break;}
}
const r={ok:z.ok,rounds:z.l,rem,cycle:out.map(x=>x[1]).join(""),len:out.length,count:out.reduce((s,x)=>s+x[1],0)};
if(!r.ok||r.rem!==57||r.len!==57||r.count!==17)throw Error("second cycle");console.log(r);

}
{

const δ=[0,52,28,4,56,32,8,60,36,12,45,40,16,30,44,20,15,48,24], A=4681;
const hb=relax(5,19,400,new Uint8Array(N));if(!hb.ok)throw Error("global rank");
const h=hb.h;
const edges=Array.from({length:N},()=>[]);
for(let s=0;s<N;s++)for(let b=0;b<2;b++)if(b||s&mask){
 const t=(s<<1&M)+b,z=19*b-5+h[s]-h[t];if(z<0)throw Error("potential");
 edges[s].push([t,z]);
}
const space=N*19, v=new Int16Array(space).fill(61), W=Array.from({length:61},()=>[]);
function put(x,d){if(d<v[x]){v[x]=d;W[d].push(x);}}
put(19*A,0);
for(let b=0;b<=60;b++)for(let j=0;j<W[b].length;j++){const x=W[b][j];if(v[x]!==b)continue;
 const u=Math.floor(x/19),k=(x%19+1)%19;for(const [t,c] of edges[u])if(b+c<=60)put(19*t+k,b+c);
}
if(String(Array.from({length:19},(_,r)=>v[19*A+r]))!==String(δ))throw Error("residues");
let V=new Int16Array(N).fill(61),W2=new Int16Array(N);V[A]=0;
const len=new Int16Array(19).fill(-1);len[0]=0;
for(let l=1;l<=43;l++){
 W2.fill(61);for(let x=0;x<N;x++)if(V[x]<=60)for(const [t,c] of edges[x])W2[t]=Math.min(W2[t],V[x]+c);
 const tmp=V;V=W2;W2=tmp;
 if(V[A]===δ[l%19]&&len[l%19]<0)len[l%19]=l;
}
const out={residue:δ,lengths:Array.from(len),max:Math.max(...len),full:h.length};if(out.max!==36||out.lengths.some(x=>x<0))throw Error("attainment");console.log(out);

}
{

const h=relax(17,57).h;
const E=Array.from({length:N},()=>[]);
for(let s=0;s<N;s++)if(!ban[s])for(const b of [0,1])if(b||s&mask){
 const u=(s<<1&M)+b;if(!ban[u])E[s].push([u,57*b-17+h[s]-h[u]]);
}
function search(len,B){
 const dead=new Int16Array(N).fill(-1),cur=new Int16Array(N).fill(-1),pre=new Int16Array(N).fill(-1);
 // Track the exact layer by sparse lists, leave obsolete array slots erased.
 let visits=0;
 for(let start=0;start<N;start++)if(!ban[start]){
  let list=[start], vals=cur, next=pre;vals[start]=0;
  for(let k=0;k<len&&list.length;k++){
   const nn=[];for(const v of list){const c=vals[v];vals[v]=-1;visits++;
    for(const [u,d] of E[v])if(u>=start&&(k+1<len||u===start)&&c+d<=B){
     if(next[u]<0){nn.push(u);next[u]=c+d;}else if(c+d<next[u])next[u]=c+d;
    }
   }const swap=vals;vals=next;next=swap;list=nn;
   if(k+1===len&&vals[start]>=0){const out={exists:true,start,cost:vals[start],visits};vals[start]=-1;return out;}
  }
 }
 return {exists:false,visits};
}
const runs=[[36,15],[39,21],[42,27],[45,33]].map(([n,k])=>[n,k,search(n,k)]);
if(String(runs.map(r=>r[2].exists))!=="true,true,true,false")throw Error("short clocks");console.log(runs);

}

```

## Complete finite prefix (independent extension)

[Shannon independently obtained the sharp onset (N=43)](rule30_middle_four_cover_exact_sharp_onset_43_20261211.md). The exact optimum for *every* shorter positive length is now below, so together the prefix and periodic tail decide every clock:

```text
 1–14: 1 1 1 2 2 2 3 4 3 4 4 4 5 5
15–28: 5 5 6 6 5 7 7 6 8 8 7 9 9 8
29–42: 9 10 9 10 11 10 10 11 11 10 12 12 11 13
```

Exactly 16 positive lengths are exceptional against the period-19 formula: 1, 2, 4, 5, 7, 10, 11, 14, 17, 20, 23, 26, 29, 36, 39, 42. The full prefix search starts at the certified density lower bound `ceil(5*N/19)`. It uses Shannon’s exact set-cover branching, fixes a selected start at zero by translation, emits one cover at each minimum, and exhausts every smaller tested size. Across the 42 lengths, all feasible and infeasible tests combined used 7,987 counted nonterminal nodes.

The second-cycle certificate above also identifies the full second critical graph: it has just the one 57-cycle after iteratively deleting tight sources and sinks. The printed word is not merely an example of the optimal mean.

```js
function solve(n,k){
 const f=(x)=>(x%n+n)%n, B=Array.from({length:n},(_,i)=>1n<<BigInt(i)),U=(1n<<BigInt(n))-1n;
 const K=[0,7,11,15], T=B.map((_,i)=>K.reduce((a,j)=>a|B[f(i+j)],0n)), A=B.map((_,i)=>K.reduce((a,j)=>a|B[f(i-j)],0n));
 const loc=new Map(B.map((x,i)=>[x,i]));
 function ct(x){let r=0;for(;x;x&=x-1n)r++;return r;}
 let calls=0;const cache=new Map();
 function go(un,avail,left,S){
  if(!un)return S;
  calls++;
  const total=ct(un);if(!left||total>4*left)return false;
  let z0=0n,n0=10,m0=-1, pool=[];
  for(let s=un;s;s&=s-1n){
   const i=loc.get(s&-s),z=A[i]&avail,t=ct(z);
   if(!t)return false;
   pool.push([t,z]);
   if(t<=n0){
    let gain=0,m=0;
    for(let r=z;r;r&=r-1n){const x=ct(T[loc.get(r&-r)]&un);gain+=x;m=Math.max(m,x);}
    if(t<n0||gain<m0){n0=t;z0=z;m0=gain;}
   }
  }
  if(n0===1){const i=loc.get(z0);return go(un&~T[i],avail&~z0,left-1,S|z0);}
  pool.sort((a,b)=>a[0]-b[0]);let used=0n,c=0;
  for(const [,z] of pool)if(!(z&used)){used|=z;if(++c>left)return false;}
  let q=0;const counts=[0,0,0,0,0];
  for(let s=avail;s;s&=s-1n){
    const i=loc.get(s&-s),g=ct(T[i]&un);if(g)counts[g]++;else avail&=~B[i];
  }
  for(let j=4,i=left;j&&i;j--){const a=Math.min(i,counts[j]);q+=a*j;i-=a;}
  if(q<total)return false;
  const key=(un<<BigInt(n))|avail;
  if((cache.get(key)??-1)>=left)return false;
  let order=[];for(let s=z0;s;s&=s-1n){const i=loc.get(s&-s);order.push([i,ct(T[i]&un)]);}
  order.sort((a,b)=>b[1]-a[1]);
  for(const [i,_] of order){
   const x=go(un&~T[i],avail&~B[i],left-1,S|B[i]); if(x!==false)return x;
   avail&=~B[i];
  }
  cache.set(key,left);return false;
 }
 const r=go(U&~T[0],U^1n,k-1,1n);return {n,k,calls,result:typeof r==="bigint"?B.map((e,i)=>r&e?i:-1).filter(x=>x>=0):r};
}


const expected=[1,1,1,2,2,2,3,4,3,4,4,4,5,5,5,5,6,6,5,7,7,6,8,8,7,9,9,8,9,10,9,10,11,10,10,11,11,10,12,12,11,13];
let nodes=0;
for(let n=1;n<=42;n++){
 for(let k=Math.ceil(5*n/19);k<=expected[n-1];k++){
  const a=solve(n,k);nodes+=a.calls;
  if((a.result!==false)!==(k===expected[n-1]))throw Error("finite prefix");
 }
}
if(nodes!==7987)throw Error("node count");
console.log({nodes,expected});
```

## Third mean: branching replaces the single optimal clock

Delete the 57 second-critical states as well as the initial 19. The exact new minimum mean is \(11/36\), certified by the feasible potential for edge cost \(36b-11\). Unlike the first and second optimal layers, its tight directed graph has a **branching** recurrent component: one strongly connected component on 76 vertices with four branching vertices. Suppress deterministic chains. The reduced component is a complete directed bipartite graph with shores \(\{1744,5840\}\) and \(\{6720,23104\}\). Each left-to-right chain has length 19 and each right-to-left chain has length 17. Thus all equality words have length divisible by 36. At length \(36m\), there are exactly \(36\cdot4^m\) equality words with a labeled initial site, so the entropy of this third optimum is \(\log 2/18\), unlike the zero-entropy first two optima.

Indeed, at a labeled initial time constrained to a left branch vertex there are \(4^m\) closed optimal walks of length \(36m\). Each word has exactly \(m\) left-branch visits among its \(36m\) possible initial sites. Double-counting the choice of labeled visit gives the factor 36. A directed cycle at this mean must use only zero reduced cost edges, so it cannot live outside that component. This is a *deleted-state* energy hierarchy, not a statement about the second or third best cover cardinality without deleting states.

### Third-component replay (standalone)


```js

const N=1<<15,M=N-1,mask=(1<<6)|(1<<10)|(1<<14);
const word="0000001001001001001", ban=new Uint8Array(N), seq=[];
for(let i=0;i<19;i++){const x=parseInt(Array.from({length:15},(_,j)=>word[(i+j)%19]).join(""),2);ban[x]=1;seq.push(x);}
if(!ban[4681]||new Set(seq).size!==19)throw Error("critical labels");
function relax(p,q,rounds=400){
 let h=new Int32Array(N),z=new Int32Array(N),mn=0;
 for(let l=1;l<=rounds;l++){
  z.set(h);let change=0;
  for(let s=0;s<N;s++)if(!ban[s]){
   const a=(s<<1)&M,b=a+1;
   if(!ban[b]&&h[s]+q-p<z[b]){z[b]=h[s]+q-p;change++;}
   if((s&mask)&&!ban[a]&&h[s]-p<z[a]){z[a]=h[s]-p;change++;}
  }
  const t=h;h=z;z=t;
  if(!change)return {ok:true,l,h};
 }
 return {ok:false,mn:h.reduce((a,b)=>Math.min(a,b),0),h};
}

const w2="100100000000011011010010000011000001001011000000000110100";
for(let i=0;i<57;i++)ban[parseInt(Array.from({length:15},(_,j)=>w2[(i+j)%57]).join(""),2)]=1;
const out=relax(11,36),h=out.h;
if(!out.ok)throw Error("third potential");
const E=Array.from({length:N},()=>[]),I=Array.from({length:N},()=>[]);
for(let x=0;x<N;x++)if(!ban[x])for(const b of [0,1])if(b||x&mask){
 const y=(x<<1&M)+b;if(!ban[y]){const c=36*b-11+h[x]-h[y];if(c<0)throw Error("third edge");if(!c){E[x].push([y,b]);I[y].push(x);}}}
const seen=new Uint8Array(N),order=[];
for(let s=0;s<N;s++)if(!ban[s]&&!seen[s]){const P=[[s,0]];seen[s]=1;
 while(P.length){const a=P.at(-1),[v,j]=a;if(j===E[v].length){order.push(v);P.pop();continue;}a[1]++;const u=E[v][j][0];if(!seen[u]){seen[u]=1;P.push([u,0]);}}}
seen.fill(0);const cycles=[];
for(let i=order.length-1;i>=0;i--){const x=order[i];if(seen[x])continue;
 const Q=[x];seen[x]=1;for(let j=0;j<Q.length;j++)for(const v of I[Q[j]])if(!seen[v]){seen[v]=1;Q.push(v);}
 if(Q.length===1&&!E[x].some(q=>q[0]===x))continue;

 const F=new Set(Q), B=Q.filter(v=>E[v].filter(([u])=>F.has(u)).length!==1).sort((a,b)=>a-b);
 if(Q.length!==76||String(B)!=="1744,5840,6720,23104")throw Error("third component");
 for(const v of B)for(const e of E[v].filter(([u])=>F.has(u))){
  let [u,b]=e,l=1;while(!B.includes(u)){
   const z=E[u].filter(([x])=>F.has(x));if(z.length!==1)throw Error("nonbranch");
   u=z[0][0];l++;
  }
  cycles.push([v,u,l]);
 }
}
const exp=[[1744,23104,19],[1744,6720,19],[5840,23104,19],[5840,6720,19],[6720,5840,17],[6720,1744,17],[23104,5840,17],[23104,1744,17]];
if(JSON.stringify(cycles)!==JSON.stringify(exp))throw Error("third transfer");
console.log({rounds:out.l,cycles});

```

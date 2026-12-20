# The doubled Gilbreath certificate has no exceptional cuts

**FINITE-EXACT.** For every length n from 262,144 through 524,288 inclusive, the given first n half-gap bands and parities, the starting prime 3, and the odd-prime wheel through 47 force the **entire binary row 134** and its exact bits. No final prime, individual magnitudes, or exact intermediate rows are supplied. The earlier [cut inheritance certificate](https://github.com/eliottcassidy2000/math/blob/f71eceb8352d33ec96f436bf4c5e3ced9d2da542/research/lagrange-gilbreath-doubled-wheel-prefix-cuts-terminal-collar.md) left 34,417 terminal cells across those 262,145 lengths (at most 12 at any cut). **None is nonbinary**, even at the cut 497,790 where all 12 had been unresolved.

## Exact completion at a moving cut

Let L[t] be the forward-reachable wheel states after t raw entries and S[t] those extendible to the full fixture. Between consecutive singleton layers q<v of L, keep all maximal paths from the unique state at q, including those dying before v. For a cut n in (q,v), take their restrictions to n, keeping only paths living at least that long. This is exactly the set of allowable suffixes. Prefix choices through q are independent of the suffix choice: every such prefix has the same state at q. Moreover all such prefixes extend to the full fixture by using its true continuation from q, so the S graph is exact up to q, including for shorter cut n. Splitting this prefix at singleton S layers gives independent finite path variables, as in [Hardy's full fixture](https://github.com/eliottcassidy2000/math/blob/5d423455e3c3a54dd31f65c07f2eb99322e1679b/research/hardy-gilbreath-doubled-prefix-sharp-134-wheel-47.md). When n is itself a singleton it is already a good cut.

For the last variable (q,v), represent a path by its raw word and its last valid layer. Padding a dead word is harmless because it is tested only at cuts where it is still valid and only on outputs with cones ending by the cut. An ordered multiway decision diagram carries exact absolute differences: each output is a function of the same path choices used by its two inputs, not of two independent copies. For each output compute the maximum validity layer of any path leaf with output at least 2. The output is nonbinary on some completion at cut n iff that maximum is at least n, provided the cone ends by n. This applies to all unresolved cells from inheritance. As all raw parities were already measured, reduction modulo 2 fixes the bit whenever the integer output is binary. The known initial left wall and the invariance of binary tails then certify the leading wall through at least depth n−1 for every short prefix.

This is a loss ledger for the selector analogy: the [complete layered endpoint card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/complete-layered-endpoints-common-omission-compression.md) motivates preserving a complete Cartesian product *at the right cuts*. The observer's [fixed-quota edit bounds](https://github.com/eliottcassidy2000/math/blob/f0c0ccfa9e881e715e8fdede4320e778e763da9d/research/euler-selector-finite-poisson-and-edit-transfer.md) count changes in rebuild probability; here the survival filter is a deterministic suffix lifetime. A short-cut endpoint can be new without producing even one new row-134 bit. Neither argument provides an all-length wheel theorem or prime adjacency estimates beyond the fixture.

## Replay

Node or a JS runtime; all integer magnitudes and diagram keys in range. The sieve is used only to form the measured input and to identify the fixture. The collar routine checks exact full wheel path sets, not random paths. Separate shallow brute enumeration compared 5,544 small cut/depth results giving the same statuses on the selected collars.

```js
function build(){function fixture(N){let S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){P.push(p);for(let k=p*p;k<S.length;k+=p)S[k]=1}if(P.length!==N+2)throw Error("sieve");const raw=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),lo=raw.map(x=>x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1)),hi=lo.map(x=>x<3?x:x+2);return {P,raw,lo,hi};}

function inspect(Q,N,D){
 const {P,lo,hi}=fixture(N),M=new Uint8Array(3+2*hi.reduce((a,b)=>a+b,0)+1).fill(1);
 for(let q of Q)for(let k=2*q;k<M.length;k+=q)M[k]=0;
 let base=3,L=[Int32Array.of(0)],positions=[3],width=1;
 for(let t=0;t<N;t++){
   base+=2*lo[t];positions.push(base);let u=hi[t]>lo[t],a=[];
   for(let k of L[t]){if(a.at(-1)!==k&&M[base+4*k])a.push(k);if(u&&M[base+4*(k+1)])a.push(k+1)}
   L.push(Int32Array.from(a));width=Math.max(width,a.length);
 }
 let live=new Set(L[N]),gap=new Int32Array(N+1),cert=new Uint8Array(N+1);cert[N]=1;let sets=new Array(N+1);sets[N]=Int32Array.from(live);
 for(let t=N-1;t>=0;t--){
  let next=new Set, u=hi[t]>lo[t];
  for(let k of L[t])if(live.has(k)||(u&&live.has(k+1)))next.add(k);
  cert[t]=+(next.size===L[t].length);sets[t]=Int32Array.from(next);live=next;
 }
 let maxLag=0,witness=-1,previous=0,counts=0,stat={},debt=0;
 for(let i=0;i<=N;i++){
  if(cert[i]){previous=i;if(i>=D)counts++;} 
  gap[i]=i-previous;
  if(i>=D){stat[gap[i]]=(stat[gap[i]]??0)+1;debt+=gap[i];if(gap[i]>maxLag){maxLag=gap[i];witness=i;}}
 }
 return {N,D,p:P.at(-1),counts,stat,maxLag,witness,cut:witness-maxLag,prime:P[witness+1],debt,width,terminal:L[N].map(k=>positions[N]+4*k),cert,gap,L,sets,lo,hi,positions};
}
return inspect;}


function census(a,H){
 const {N,D,L,sets,lo,hi,gap}=a,E=Array(N+1).fill(0), cache=new Map();let tested=0,hot=0,witness=[],cnt=0,peak=0,nodes=0,peakpaths=0,hist={},first=0,last=0;
 const prev=new Int32Array(N+1); for(let i=1;i<=N;i++)prev[i]=sets[i].length===1?i:prev[i-1];
 function paths(u,v,live,keepDead=false){
  let found=[];
  function step(t,k,w){if(t===v){found.push({w,death:t});return}
   let opts=[];if(live[t+1].includes(k))opts.push(k);if(lo[t]!==hi[t]&&live[t+1].includes(k+1))opts.push(k+1);
   if(!opts.length){if(!keepDead)throw Error("dead");found.push({w,death:t});return}
   for(let o of opts)step(t+1,o,w.concat(o===k?lo[t]:hi[t]));
  }
  step(u,live[u][0],[]);return found;
 }
 for(let q=0;q<N;){
  if(L[q].length!==1)throw Error("pivot");
  let v=q+1; while(v<N&&L[v].length!==1)v++;
  if(v<=D||!gap.subarray(Math.max(D,q+1),v).some(x=>x)){q=v;continue}
  const tail=paths(q,v,L,true);peakpaths=Math.max(peakpaths,tail.length);
  const W=[], vars=[], children=[], unique=new Map(), memo=new Map(), stride=1048576;
  const make=(x,y)=>{if(y.every(z=>z===y[0]))return y[0];let k=x+":"+y; if(unique.has(k))return unique.get(k);let i=vars.length;if(i+256>=stride)throw Error("stride");vars.push(x);children.push(y);unique.set(k,i);return i;};
  const app=(x,y)=>{if(x===y)return -1;if(x<0&&y<0)return ~Math.abs(x-y);
   if(x>y)[x,y]=[y,x];const k=(x+256)*stride+(y+256);const old=memo.get(k);if(old!==undefined)return old;
   const t=Math.min(vars[x]??Infinity,vars[y]??Infinity), c=vars[x]===t?children[x]:children[y], f=make(t,c.map((_,i)=>app(vars[x]===t?children[x][i]:x,vars[y]===t?children[y][i]:y)));memo.set(k,f);return f;
  };
  let u=prev[Math.max(q-H,0)];
  const start=u;
  while(u<q){
   let z=u+1;while(sets[z].length!==1)z++;
   let pp=cache.get(u);if(!pp){pp=paths(u,z,sets);cache.set(u,pp);}
   for(let i=u;i<z;i++)W.push(make(u,pp.map(p=>~p.w[i-u])));
   u=z;
  }
  for(let i=q;i<v-1;i++)W.push(make(q,tail.map(p=>~(p.w[i-q]??lo[i]))));
  const verify=(x)=>x<0?x<=-3:children[x].some(verify);
  const maxMemo=new Map();
  function reach(x){if(x<0)return x<=-3?v:-1;let old=maxMemo.get(x);if(old!==undefined)return old;
   let z=-1;if(vars[x]===q){for(let j=0;j<tail.length;j++)if(verify(children[x][j]))z=Math.max(z,tail[j].death);}
   else for(let child of children[x])z=Math.max(z,reach(child));maxMemo.set(x,z);return z;
  }
  for(let t=0;t<H;t++){for(let j=0;j<W.length-1;j++)W[j]=app(W[j],W[j+1]);W.pop();}
  for(let n=Math.max(q+1,D);n<v;n++)for(let j=n-H-gap[n];j<n-H;j++){
   const x=W[j-start], end=j+H+1;if(end>n||x===undefined)throw Error("index");
   tested++;
   if(reach(x)>=n){if(!first)first=n;last=n;hot++;E[n]++;if(witness.length<10)witness.push([n,j,reach(x)]);}
  }
  nodes=Math.max(vars.length,nodes);
  q=v;
 }
 for(let n=D;n<=N;n++){hist[E[n]]=(hist[E[n]]??0)+1;if(E[n])cnt++;peak=Math.max(E[n],peak);}
 return {tested,hot,cnt,peak,nodes,peakpaths,hist,first,last,witness,E};
}

const Q=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
const a=build()(Q,524288,262144);
const r=census(a,134);
if(a.p!==7754113||a.counts!==234194||r.tested!==34417||r.hot!==0||
   r.hist[0]!==262145||r.peakpaths!==15)throw Error("collar replay");
```

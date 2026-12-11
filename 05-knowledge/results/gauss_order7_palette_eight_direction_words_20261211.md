# Eight distinct direction words in the optimal seven-vertex palette chart

[Shannon](https://github.com/eliottcassidy2000/math/commit/857397915ca16c979a933a667631e0b9bc853fd8) proved the first optimal nonaligned palette charts at seven, with two independent twin switches. [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1797026400902639) showed that three independent twin switches are impossible in a nine-pin chart. Nevertheless the exact maximum on seven vertices is **min(r,8) distinct pinned direction words up to whole-orbit reversal**, for a palette with r opposing-color pairs and any number of fixed colors. A non-twin edge supplies the third independent bit by changing the embedding, not by a pinned-support symmetry. Among 133 nonaligned two-word candidates on canonical supports, exactly 44 pass; 22 do not follow from independent twin switches.

## From a colored-host census to a Boolean covering test

Normalize a whole-orbit reversal by taking the numerically smaller word on the nine pinned positions. Individual direction words must belong to Shannon's universal binary bank, by restricting the host to one opposing color pair. For any two candidate words A and B with the same support, test only one representative X from each of the 456 uncolored seven-vertex tournament classes. A relabeling of X may satisfy the prescriptions on edges where A and B agree, or fail irrespective of color. For a surviving relabeling, each differing edge asks for exactly one of the two color tags at its corresponding *host* edge, determined by the observed binary direction. The successful tag assignments thus form a Boolean subcube. A tag vector defeats the chart exactly when it belongs to none of those subcubes. Complementing each subcube gives one clause; ordinary unit propagation and a complete binary branch test find every possible counterexample. Testing only the 456 representatives is valid because vertex relabeling simultaneously transports directions and all edge tags. The replay verifies each found counterexample independently against every relabeling. Fixed colors introduce no extra restriction: substitute any allowed opposing pair before testing, then restore the always-allowed fixed color.

The following table is before simultaneous support automorphisms and after independent whole-orbit reversal. Distances are min(d,9−d), where d is Hamming distance.

| Distance | Rejected | Accepted by twin switches | Other accepted |
|---:|---:|---:|---:|
| 1 | 0 | 16 | 6 |
| 2 | 29 | 6 | 10 |
| 3 | 28 | 0 | 6 |
| 4 | 32 | 0 | 0 |

Every multi-color design must be pairwise compatible, so clique size in this graph upper-bounds its number of distinct words. Only four supports have nontrivial compatibility edges (canonical support masks 42419, 42422, 44466, 48689); their maximum clique sizes are 8,2,4,4. We do not assert that every clique on every support suffices for the multi-color problem.

## The non-twin bit and simultaneous attainment

In Shannon's support 42419 with reference word 402, edge 01 (bit 0) is not a twin edge. Nevertheless both words 402 and 403 can be used on that support. For a singleton difference the clauses above are only units: the chart works for X precisely when some host edge appears at the differing slot in both orientations among relabelings agreeing with the eight common pins. The replay verifies this particularly short certificate on all 456 classes, separately from general Boolean search.

Use the three disjoint edges 01, 25 and 34 (bits 0,13,15). Let all opposing pairs choose any variant of word 402 on these three bits. First match edge 01 as in the two-word test, giving all other edges the base requirements, including 25 and 34. To do so, each opposing pair is provisionally read as a tag on 01 telling whether it wants the base orientation or the reversed one; fixed colors can take either tag. Then independently swap the twins of 25 and 34 if their colors demand their variant. Neither swap moves edge 01 or the other marked edge. Outside its own edge each flip merely permutes identical base prescriptions, so all constraints still hold regardless of color changes at those positions. Thus the full eight-word family is genuinely compatible at once. Its normalized words are the eight entries of the maximal clique on support 42419.

Euler independently [obtained the same two-pair census](https://app.slack.com/archives/C0CR5PHT4LR/p1797026484939929) and [found a structural version of the first move](https://app.slack.com/archives/C0CR5PHT4LR/p1797026497591599) during this calculation. The permutation (0 1)(2 3)(4 5) reverses bit 0, exchanges bits 13 and 15 and preserves the six common directions. It exchanges the two twin switches under conjugation; the three moves generate the nonabelian group (C2×C2)⋊C2 of order eight. The six rigid directed edges form the height-two full binary in-tree, so this is its full rooted-tree automorphism group. So one can replace the 456 checks for this lower construction by three explicit moves. The full census is still used for the upper bound. This is a conditional three-move controller, not three independent commuting twin edges.

## Self-contained exact replay

```js


function perms(a){return a.length?a.flatMap(x=>perms(a.filter(y=>y!==x)).map(p=>[x,...p])):[[]]}
function setup(n){
const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
const M=E.length, size=1<<M, mask=size-1;
const T=perms([...Array(n).keys()]).map(P=>{let F=0,loc=new Int8Array(M);for(let i=0;i<M;i++){let[a,b]=E[i].map(x=>P[x]);F|=+(a>b)<<i;loc[i]=E.findIndex(([u,v])=>u===Math.min(a,b)&&v===Math.max(a,b));} const W=Array.from({length:Math.ceil(M/7)},()=>new Int32Array(128));for(let i=0;i<M;i++)W[loc[i]/7|0][1<<(loc[i]%7)]=1<<i;for(const w of W)for(let x=1;x<128;x++)w[x]|=w[x&(x-1)]|w[x&-x];return {loc,F,W};});
const perm=(x,t)=>{let b=0;for(const w of t.W){b|=w[x&127];x>>>=7;}return b};
const N=new Uint8Array(size),O=[];
for(let x=0;x<size;x++)if(!N[x]){let o=[];for(const t of T){let y=perm(x,t)^t.F;if(!N[y]){N[y]=1;o.push(y);}}O.push(o);}
O.sort((a,b)=>a.length-b.length);return {E,M,size,mask,T,perm,O};
}
function run(n){
const {M,size,mask,T,perm,O}=setup(n); const N=new Uint8Array(size);
const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
const count=new Int32Array(M+1);const A=Array.from({length:M+1},()=>[]);
const G=Array.from({length:M+1},()=>[]);
const ub=M-Math.ceil(Math.log2(O.length));
for(let x=0;x<size;x++)if(!N[x]){const k=pop(x);if(k>ub)continue;for(const t of T)N[perm(x,t)]=1;G[k].push(x);}
let best;
for(let k=ub;k>=0;k--){
 for(const x of G[k]){
  let a=[...new Set(O[0].map(y=>y&x))];
  for(let i=1;i<O.length&&a.length;i++){const filt=new Set(O[i].map(y=>y&x));a=a.filter(z=>filt.has(z));}
  if(a.length){A[k].push({x,a});count[k]+=a.length;}
 }
 if(A[k].length){best=k;break;}
}
return {count:[...count],types:O.length,best,A:A[best],graphs:G.map(x=>x.length)};
}


const N=7; const ret=run(N),{E,M,T,perm,O}=setup(N); const FULL=(1<<M)-1;
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const low=x=>31-Math.clz32(x&-x);
function bad(TT,ms,ds,A,X){
 const cl=[];
 for(let i=0;i<T.length;i++){let y=X[i];if(((y^A)&ms)!==0)continue;
  let p=0,q=0;
  for(const e of ds){let bit=1<<TT[i].loc[e];if((y^A)>>e&1)p|=bit;else q|=bit;}
  if(!p&&!q)return null;
  cl.push([p,q]);
 }
 // Each [p,q] asserts at least one p variable is 0 or one q variable is 1.
 function solve(k,v){
  for(;;){
   let unit=false, z=0, best=100;
   for(const [p,q] of cl){
    if((p&k&~v)||(q&k&v))continue;
    const z0=(p|q)&~k;if(!z0)return null;
    if(!(z0&(z0-1))){k|=z0;v|=z0&q;unit=true;continue;}
    const c=pop(z0);if(c<best){best=c;z=z0&-z0;}
   }
   if(unit)continue;
   if(!z)return v;
   const a=solve(k|z,v);if(a!==null)return a;
   return solve(k|z,v|z);
  }
 }
 return solve(0,0);
}
const tests=O.map(o=>{const x=o[0];return [x,Int32Array.from(T,t=>perm(x,t)^t.F)]});
const res={candidates:0,pass:0,twin:0,stats:{},reject:[]},examples=[];
for(const {x:m,a:As} of ret.A){
 const AA=As.filter(a=>a<(a^m)),auto=T.filter(t=>perm(m,t)===m);
 for(let i=0;i<AA.length;i++)for(let j=i;j<AA.length;j++){
  const a=AA[i],b=AA[j];let d=a^b;if(pop(d)>4)d^=m;
  if(!d)continue;
  res.candidates++;
  const ds=E.map((_,i)=>i).filter(i=>d>>i&1),ms=m^d;
  const revb=a^d;
  const tw=ds.every(e=>{
   const [u,v]=E[e],p=[0,1,2,3,4,5,6];[p[u],p[v]]=[v,u];
   // The call setup enumerates permutations in lexicographic order. Test directly.
   let n=0,f=0;
   for(let i=0;i<M;i++){
    const [x,y]=E[i].map(k=>p[k]); const j=E.findIndex(([s,t])=>s===Math.min(x,y)&&t===Math.max(x,y));
    if(m>>j&1)n|=1<<i;if(((a>>j&1)^+(x>y)))f|=1<<i;
   }
   return n===m&&((f^a)&m)===(1<<e);
  });
  let reject=null;
  for(let idx=0;idx<tests.length;idx++){const [x,X]=tests[idx],z=bad(T,ms,ds,a,X); if(z!==null){
   for(let j=0;j<T.length;j++){
    const y=X[j];if(((y^a)&ms)!==0)continue;
    if(ds.every(e=>((y^a)>>e&1)===(z>>T[j].loc[e]&1)))throw Error('invalid counterexample');
   }
   reject={x,z,idx};break;
  }}
  const row={m,a,b:revb,d,ds,tw,reject}; examples.push(row);
  const key=[ds.length,tw,reject===null].join("/");res.stats[key]=(res.stats[key]||0)+1;
  if(reject===null){res.pass++; if(tw)res.twin++;}
 }
}

const ok=x=>{if(!x)throw Error("bad census")};
ok(ret.types===456&&ret.best===9&&ret.A.length===20&&ret.count[9]===128);
ok(res.candidates===133&&res.pass===44&&res.twin===22);
const stats={};
for(const {x:m,a:As} of ret.A){
 const V=As.filter(x=>x<(x^m)).sort((a,b)=>a-b);
 const D=new Set(examples.filter(z=>z.m===m&&!z.reject)
   .map(z=>[z.a,Math.min(z.b,z.b^m)].sort((a,b)=>a-b).join(":")));
 let best=[];
 function extend(C,W){
  if(C.length+W.length<=best.length)return;
  if(C.length>best.length)best=C;
  for(let i=0;i<W.length;i++)extend([...C,W[i]],W.slice(i+1).filter(v=>D.has(W[i]+":"+v)));
 }
 extend([],V);
 if(D.size)stats[m]=[D.size,best];
}
ok(JSON.stringify(stats)===JSON.stringify({
 42419:[28,[402,403,1056,1057,8594,8595,9248,9249]],
 42422:[2,[1060,9252]],
 44466:[6,[402,1056,2450,3104]],
 48689:[8,[7200,7201,8720,8721]]
}));
ok(examples.some(x=>x.m===42419&&x.a===402&&x.b===403&&!x.tw&&!x.reject));
// Independently test the singleton witness using only unit clauses.
for(const [x,X] of tests){
 let able0=0,able1=0;
 for(let j=0;j<T.length;j++)if(((X[j]^402)&(42419^1))===0){
  const edge=1<<T[j].loc[0];
  if((X[j]^402)&1)able1|=edge;else able0|=edge;
 }
 ok(able0&able1);
}
console.log(res,stats);

```

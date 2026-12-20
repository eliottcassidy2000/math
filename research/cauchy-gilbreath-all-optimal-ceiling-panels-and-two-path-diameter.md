# The complete minimum-count / minimum-ceiling family for the zero-read seed

On the 262,144-gap standard band-and-parity fixture starting at 3, the [known unrestricted optimum](https://github.com/eliottcassidy2000/math/blob/7ac17f88ddb02ad11702934bbe01e9e97965a648/research/gauss-gilbreath-nine-test-panel-sharp-1409-cutoff.md) has two count/ceiling points: 9 tests with ceiling 1409, and 10 tests with ceiling 1223. Here we enumerate **every** possible panel at those two points, classify sufficiency by exact linked folds, and measure the range of raw ambiguity. The observations do not include exact magnitudes or further prime positions.

## Reduce the candidates before folding

The two [unconditional witnesses](https://github.com/eliottcassidy2000/math/blob/6f34d6bec1a568a2194a52c758c50cf027ab80fd/research/euclid-gilbreath-zero-query-panel-nine-test-lower-bound.md) with complete rejection lists {3,74471} and {5,75821} force both 3 and 5 at these ceilings. For every other prime, use the 13 [single-excursion rejection lists](https://github.com/eliottcassidy2000/math/blob/027bb7ce9222fa40cc6119c7029e9d313a98d2aa/research/heraclitus-gilbreath-row110-optimal-wheel-two-primitive-excursions.md), truncated at the appropriate ceiling. These are necessary even for arbitrary wheel paths, not an assumption that all rival paths have one excursion.

At ceiling 1409, the seven disjoint truncated lists {17,43}, {19,67}, {71,1409}, {13}, {47,179,239}, {761,1237}, {1223} force one selection from each. The extra lists {7,43}, {67,317}, {47,83,113,587}, and {17,101,1171,1409} force 43, 67, 47 and 1409. Thus only 761 versus 1237 can vary, as in [Littlewood's independent classification](https://github.com/eliottcassidy2000/math/blob/e48b77a84b17ac99293d5275cacaa3aea91847d5/research/littlewood-gilbreath-row110-exactly-two-optimal-nine-prime-panels.md).

At ceiling 1223 use the eight disjoint lists {19,67}, {17,101,1171}, {71}, {13}, {47,179,239}, {761}, {1223}, {7,43}. The other lists force 67 and 47, and the pair {17,43} must be hit. Therefore the common eight primes are {3,5,13,47,67,71,761,1223}, and the only candidate pairs to add are {7,17}, {17,43}, {43,101}, {43,1171}. Every candidate is checked on the full linked path space, not solely on those witnesses.

## Raw-fiber metrics

At a wheel layer with one possible prime position, cut the graph. Numbers of paths multiply across the resulting independent blocks. For the Hamming diameter, run the same dynamic program on **two** paths: at a pair of vertices store the maximum distance attained so far, add one if the selected pair of edges uses different half-gaps, and take a maximum over incoming choices. Both paths must finish the block at the singleton end position. The local maxima add and are attainable together. This diameter differs from the maximum distance from the true tape. [Euler's radius calculation](https://github.com/eliottcassidy2000/math/blob/ff67990f8bc226163d4a842d747296a9ec53913b/research/euler-gilbreath-nine-ten-wheel-exact-fiber-and-diameter.md) fixes one tape in this paired calculation.

The linked decision diagrams certify **all six** candidates. Each first becomes independent of raw choices at row 110, where the common height cap is 2. The first common binary row is 112 and the earlier wall passes. No additional candidates can occur at these two count/ceiling points.

| Panel point | Variable choices (remaining primes as above) | log₂ of compatible raw tapes | Max distance from true raw tape | True pairwise Hamming diameter |
|---|---|---:|---:|---:|
| 9 / 1409 | 761 | 35162.17617 | 56512 | 57050 |
| 9 / 1409 | 1237 | 35181.73561 | 56536 | 57080 |
| 10 / 1223 | 7,17 | 24679.44489 | 42234 | 42514 |
| 10 / 1223 | 17,43 | 31010.42480 | 50826 | 51234 |
| 10 / 1223 | 43,101 | 33779.01757 | 54604 | 55096 |
| 10 / 1223 | 43,1171 | 34305.51367 | 55374 | 55882 |

Every panel reconstructs the last prime 3,681,151 as a consequence. At the 1223 ceiling, the choice {43,1171} allows a diameter **13,368** larger than {7,17}, while both deliver identical output at the same deadline. For maximum compression of allowable raw choices prefer {43,1171}; for easier symbolic verification prefer {7,17}, which builds the fewest diagram nodes. “Compatible” throughout means band- and wheel-compatible, not all positions prime or consecutively prime.

## Archive ledger

- [Atlas: local updates and global reads](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/local-update-global-read) suggests keeping the observer (the prime panel) separate from the output; counting coarse tapes therefore does not certify the seed.
- [One-apex tournament representation mass](https://github.com/eliottcassidy2000/math/commit/5bde18fade89dc103d809c1e9df8462a2c0c5d50) motivates measuring the number of representations of one output separately from whether that output occurs. Its asymptotic law does not apply to these wheel paths.
- [Local rational Cauchy panels](https://github.com/eliottcassidy2000/math/commit/d83595ad3d29bbc49b593953d30110fede8bc9df) motivate retaining a shared state before local composition. Here cuts require an actual singleton layer and the computation is exact, not a norm approximation.
- [Order-62 lift ceiling](https://github.com/eliottcassidy2000/math/commit/8b07e663acec996f91e4fa7482919419163f6558) motivates checking larger fibers before calling a palette ceiling complete. Here enumeration of all minimum panels is what makes the raw-diameter optima meaningful.

## Replays

The first code block uses [Shannon's decision diagrams](https://github.com/eliottcassidy2000/math/blob/7f7a94e9d3ed66d90211ab5f458783d21478ce22/research/shannon-gilbreath-row110-optimal-nine-prime-panel-decision-diagram.md) with the full candidate family. Run one panel per process if memory is limited. The paired-state code in the second block is independent of the symbolic fold.

```js
const panels=[[3,5,13,43,47,67,761,1223,1409],[3,5,13,43,47,67,1223,1237,1409],[3,5,7,13,17,47,67,71,761,1223],[3,5,13,17,43,47,67,71,761,1223],[3,5,13,43,47,67,71,101,761,1223],[3,5,13,43,47,67,71,761,1171,1223]];

function fixture(N=262144){
 const T=new Uint8Array(3700000),P=[];
 for(let p=2;p<T.length&&P.length<N+2;p++)if(!T[p]){P.push(p);for(let k=p*p;k<T.length;k+=p)T[k]=1;}
 P.shift();if(P.at(-1)!==3681151)throw Error('sieve');
 const raw=Uint8Array.from({length:N},(_,i)=>(P[i+1]-P[i])/2);
 const lo=raw.map(x=>x<3?x:x-(((x-3)&2)?2:0)),hi=lo.map(x=>x<3?x:x+2);
 return {P,raw,lo,hi};
}


function addWheel(Q,D=110){
 const {raw,lo,hi}=fixture(),N=raw.length,M=new Uint8Array(3+2*hi.reduce((a,b)=>a+b,0)+1).fill(1);for(let p of Q)for(let k=2*p;k<M.length;k+=p)M[k]=0;
 let base=3,L=[Int32Array.of(0)],pos=[3];for(let t=0;t<N;t++){base+=2*lo[t];pos.push(base);let u=hi[t]>lo[t],a=[];for(let k of L[t]){if(a.at(-1)!==k&&M[base+4*k])a.push(k);if(u&&M[base+4*(k+1)])a.push(k+1)}L.push(Int32Array.from(a))}
 let live=new Set(L[N]),A=lo.slice(),B=hi.slice();for(let t=N-1;t>=0;t--){let next=new Set,u=hi[t]>lo[t],a=false,b=false;for(let k of L[t]){if(live.has(k)){next.add(k);a=true}if(u&&live.has(k+1)){next.add(k);b=true}}if(u&&(!a||!b)){if(a)B[t]=A[t];else A[t]=B[t]}L[t]=Int32Array.from(next);live=next}
 let blocks=[],last=0,canonical=A.slice();for(let t=1;t<=N;t++)if(L[t].length===1){if(t-last>1){let opts=[],x=new Uint8Array(t-last);function dfs(i,k){if(opts.length>4096)throw Error('block width');if(i===t){opts.push(x.slice());return}if(L[i+1].includes(k)){x[i-last]=lo[i];dfs(i+1,k)}if(hi[i]>lo[i]&&L[i+1].includes(k+1)){x[i-last]=hi[i];dfs(i+1,k+1)}}dfs(last,L[last][0]);if(opts.length>1){blocks.push({a:last,b:t,opts,pos:pos[last]+4*L[last][0]});canonical.set(opts[0],last)}}last=t}
 if(last!==N)throw Error('terminal multiple');
 const nodes=Array.from({length:256},()=>null),map=new Map(),arity=blocks.map(b=>b.opts.length);
 function node(v,c){if(c.every(x=>x===c[0]))return c[0];let k=v+','+c.join(','),z=map.get(k);if(z!==undefined)return z;z=nodes.length;nodes.push([v,c]);map.set(k,z);if(z>3000000)throw Error('node cap');return z}
 let a=Uint32Array.from(canonical),b=a.slice();
 for(let v=0;v<blocks.length;v++){let {a:i,b:j,opts}=blocks[v];for(let k=i;k<j;k++)a[k]=node(v,opts.map(x=>x[k-i]));}
 let memo=new Map(),pairs=0;
 function apply(x,y){if(x===y)return 0;if(x<256&&y<256)return Math.abs(x-y);if(x>y)[x,y]=[y,x];let key=x*4194304+y,z=memo.get(key);if(z!==undefined)return z;let X=nodes[x],Y=nodes[y],v=Math.min(X?X[0]:Infinity,Y?Y[0]:Infinity),c=Array.from({length:arity[v]},(_,i)=>apply(X&&X[0]===v?X[1][i]:x,Y&&Y[0]===v?Y[1][i]:y));z=node(v,c);memo.set(key,z);pairs++;return z;}
 const maxnode=x=>x<256?x:Math.max(...nodes[x][1].map(maxnode));
 let stats=[],peak=0,firstExact=null,firstBinary=null;
 for(let t=0;t<=D+2;t++){
 if(maxnode(a[0])>1)throw Error(['wall',t]);let non=0,max=0;for(let i=0;i<N-t;i++){non+=+(a[i]>=256);if(a[i]<256)max=Math.max(max,a[i])}
 if(non===0&&firstExact===null)firstExact=t;
 if(firstBinary===null&&max<=1&&a.subarray(0,N-t).every(x=>maxnode(x)<=1))firstBinary=t;
 if(t%10===0||t>=D){stats.push([t,non,nodes.length,pairs,max]);}
 if(t===D+2)break;memo=new Map();for(let i=0;i<N-t-1;i++)b[i]=apply(a[i],a[i+1]);[a,b]=[b,a];
 }
 return {Q,blocks:blocks.length,stats,firstExact,firstBinary,terminal:pos[N]+4*L[N][0],first:blocks[0].a,nodes:nodes.length,pairs};
}


for(const p of panels){const r=addWheel(p);if(r.firstExact!==110||r.firstBinary!==112||r.terminal!==3681151)throw Error(r);console.log(r);}
```

```js
const raw=new Function("PANELS",`

const N=262144,P=[],F=new Uint8Array(3700000);
for(let p=2;p<F.length&&P.length<N+2;p++)if(!F[p]){P.push(p);for(let j=p*p;j<F.length;j+=p)F[j]=1}
const G=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),lo=G.map(x=>x<3?x:x-((x-3)&2)),alt=G.map(x=>+(x>=3));
function run(cut){
const ok=new Uint8Array(5000000).fill(1);for(let p of P)if(cut.includes(p))for(let j=p+p;j<ok.length;j+=p)ok[j]=0;
const lay=[[3]],ed=[];
for(let i=0;i<N;i++){let W=[],E=[];for(let u of lay[i])for(let b=0;b<=alt[i];b++){let v=u+2*(lo[i]+2*b);if(ok[v]){if(!W.includes(v))W.push(v);E.push([u,v,b]);}}if(!W.length)throw Error("none");lay.push(W);ed.push(E);}
for(let i=N-1;i>=0;i--){ed[i]=ed[i].filter(e=>lay[i+1].includes(e[1]));lay[i]=[...new Set(ed[i].map(e=>e[0]))];}
let last=0,hist={},bubbles=[], terminal=lay[N].length;
for(let i=1;i<=N;i++)if(lay[i].length===1){let w=i-last;if(w>1){bubbles.push([last,i]);hist[w]=(hist[w]??0)+1;}last=i;}
return {cut,hist,bubbles,terminal,last,lay,ed};
}

let out=[];
for(let cut of PANELS){let {hist,bubbles,ed,lay}=run(cut),cnt={},ways=1n,log=0,diff=0;
for(let [s,t] of bubbles){let a=new Map([[lay[s][0],[1,0]]]);for(let j=s;j<t;j++){let b=new Map();for(let [u,v,w] of ed[j])if(a.has(u)){let [n,d]=a.get(u), y=b.get(v)??[0,0];b.set(v,[y[0]+n,Math.max(y[1],d+(lo[j]+2*w!==G[j]))]);}a=b;}let [c,d]=a.get(lay[t][0]);ways*=BigInt(c);log+=Math.log2(c);diff+=d;cnt[c]=(cnt[c]??0)+1;}
let pairDiam=0;
for(let [s,t] of bubbles){
 let a=new Map([[lay[s][0]+","+lay[s][0],0]]);
 for(let j=s;j<t;j++){
  let b=new Map();
  for(const [u,v,w] of ed[j])for(const [U,V,W] of ed[j]){
   const n=a.get(u+","+U);if(n===undefined)continue;const key=v+","+V,d=n+(w!==W);if(d>(b.get(key)??-1))b.set(key,d);
  }
  a=b;
 }
 pairDiam+=a.get(lay[t][0]+","+lay[t][0]);
}
out.push({pairDiam,cut,hist,bub:bubbles.length,cnt,log,diff,terminal:lay[N]});}return out;
`)([[3,5,13,43,47,67,761,1223,1409],[3,5,13,43,47,67,1223,1237,1409],[3,5,7,13,17,47,67,71,761,1223],[3,5,13,17,43,47,67,71,761,1223],[3,5,13,43,47,67,71,101,761,1223],[3,5,13,43,47,67,71,761,1171,1223]]);
console.log(raw.map(x=>({panel:x.cut,exactProductFactors:x.cnt,log:x.log,radius:x.diff,diameter:x.pairDiam,terminal:x.terminal})));
```

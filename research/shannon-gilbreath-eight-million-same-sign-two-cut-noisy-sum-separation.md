# Eight-million row174: two same-sign switches, one checksum, and exact sums beat interval bits

The [complete fixed compiler](https://github.com/eliottcassidy2000/math/blob/3e76993034176c6c9f210637d7d55b1d77a1b348/research/shannon-gilbreath-eight-million-sharp174-exact-two-prime-augmentation.md) left eight bad cylinders under the seven-prime panel {3,5,7,11,13,61,151}. Local replay of the two hot clusters gives exactly two minimal physical difference supports:

    {5417987,5417988}
    {6957866,6957867}

Both are adjacent half-gap swaps (5,3)→(3,5); the second shifts candidate 122,164,667 down to 122,164,663=809·151007. Their *only* displaced cut on the pure witness paths is respectively A=5417988 and B=6957867. Both cut shifts, in cumulative half-gap units, belong to {0,−2} for every allowed complete path. The two clusters are separated by singleton wheel positions and disjoint output cones, so the four combinations of these pure bad witnesses are allowed and every nonempty combination changes row174. Fixing both A,B to their actual positions forces the binary row by the exact local support check.

## A new distinction from opposite-cut compaction

For row161 we paired opposite shifts, so one interval difference pins both ends. Here both cut shifts are negative. One physical interval cannot certify row174, even if it reports the exact sum: a comparator between A and B misses the simultaneous swap, and any other interval touches at most one of them. Two prefix-sum bits suffice: ask whether the sum is 1 mod3 on [0,A) and [0,B). If an aggregate is physically available, **a single binary checksum of the sum of the two cumulative half-gap sums** suffices: its reference residue is 2 mod3; the possible error is 0,−2,−4, and only zero passes. This last is not a single interval, but a sum of two marks, counting the shared prefix twice. Same-sign cuts call for a sum, opposite-sign cuts for a difference.

For fixed distinct physical interval reports with transcript distance D≥2, the optimum is 2D−1 as long as D−1 forced neutral anchor positions are available for each cut; D=1 needs two. Pure singleton witnesses each require D distinguishing comparisons and only the unique A–B interval can distinguish both. For the upper bank use A–B and D−1 distinct neutral comparisons from each cut. The one-active case has distance D, the both-active case distance 2(D−1)≥D. An upper bound here uses neutral anchors independent of the two shifts; the lower is unrestricted.

## One silent error: exact interval sums genuinely help

In contrast to the earlier row161 result, with distinct adaptive queries **one wrong binary interval answer needs five attempts but full exact interval sums need only four**, sharp even for arbitrary endpoints.

The four explicit pure worlds have displacement vector (a,b)∈{0,−2}². Every arbitrary interval observes one of a, b, b−a, its negative, or a constant. On this hard family any endpoint outside A,B is neutral. Grant unlimited distinct anchor comparisons of the first two types, but only one comparison between A and B. For binary queries even arbitrary predicates of the exact integer subtotal give, up to complementation, just five nonconstant masks on the four worlds (A, B, A XOR B, A-only, B-only). The last three all use the unique A–B interval. A simple four-world lie-state minimax gives no four-query strategy, and five fixed equality bits suffice from the preceding distance construction.

For full integer sums the A–B comparison has three informative outcomes −2,0,+2, rather than a binary mask. The following four-attempt adaptive tree works: q=0 reads A's displacement against a fresh neutral anchor, q=1 B's displacement against a fresh neutral anchor, q=2 the signed difference b−a. Every answer is the reported displacement from the actual reference sum, and other is any impossible reported value. The same q=0 or1 may appear several times, but use different forced-zero cuts (e.g. the initial fixed bands); no physical interval is repeated. The q=2 interval occurs at most once. On the true world the tree accepts despite one lie; on all three nonzero worlds it rejects despite one lie. A bad row has a nonzero cut vector by the proven local certificate, so this is valid on the full fixture. It is actual-reference certification, not general identification of arbitrary row outputs.
```js
const tree={"q":0,"branch":{"0":{"q":1,"branch":{"0":{"q":2,"branch":{"0":"accept","2":{"q":0,"branch":{"0":"accept","-2":"reject"}},"-2":{"q":1,"branch":{"0":"accept","-2":"reject"}},"other":"accept"}},"-2":{"q":1,"branch":{"0":{"q":1,"branch":{"0":"accept","-2":"reject"}},"-2":"reject","other":"reject"}},"other":{"q":1,"branch":{"0":"accept","-2":"reject"}}}},"-2":{"q":0,"branch":{"0":{"q":0,"branch":{"0":{"q":1,"branch":{"0":"accept","-2":"reject"}},"-2":"reject"}},"-2":"reject","other":"reject"}},"other":{"q":0,"branch":{"0":{"q":1,"branch":{"0":"accept","-2":"reject"}},"-2":"reject"}}}};
```

The following minimax code independently checks the lower and upper for both alphabets. Each mask records response classes. A and B are sets of worlds compatible with zero or exactly one consumed lie, respectively.
```js
const V=[[0,0],[-2,0],[0,-2],[-2,-2]];
const binary=[[5,10],[3,12],[9,6],[13,2],[11,4]];
const integer=[0,1,2].map(i=>{let M=new Map;V.forEach((x,j)=>{let y=i<2?x[i]:x[1]-x[0];M.set(y,(M.get(y)||0)|1<<j)});return [...M.values(),0]});
function budget(Q,limit){let memo=new Map();function f(a,b,d,u){if(!((a|b)&1)||!((a|b)&14))return 0;if(!d)return 99;let k=[a,b,d,u].join();if(memo.has(k))return memo.get(k);let z=99;for(let i=0;i<Q.length;i++){if(i>=2&&u)continue;let worst=0;for(let C of Q[i]){let D=15^C,na=a&C,nb=(b&C)|(a&D);if(na||nb)worst=Math.max(worst,f(na,nb,d-1,u||i>=2))}z=Math.min(z,1+worst)}memo.set(k,z);return z}return f(15,0,limit,false)}
if(budget(binary,4)<=4||budget(binary,5)!==5||budget(integer,3)<=3||budget(integer,4)!==4)throw Error("minimax");
```

## Exact local replay

The singletons bounding the clusters were [5417976,5418160] and [6957699,6957890]. The final eight-million prefix certificate already proves all other cells binary. To reproduce the local support bank from bands and wheel without a supplied endpoint, forward scan to the last singleton before each cone, then continue until the first singleton after its right endpoint. Backward prune this short interval, factor its independent singleton blocks, and enumerate bad ADD leaves with their raw difference supports. This code reports the two support pairs and all candidate cut displacement profiles:
```js
function fixture(N){const limit=Math.ceil(2*N*Math.log(2*N)),S=new Uint8Array((limit>>1)+1),lo=new Uint8Array(N),hi=new Uint8Array(N),raw=new Uint8Array(N);let prev=0,j=0,lastPrime=0;for(let p=3;p<limit;p+=2)if(!S[p>>1]){if(p*p<limit)for(let k=p*p;k<limit;k+=2*p)S[k>>1]=1;if(prev){let x=(p-prev)/2;if(x>255)throw Error('raw overflow');let a=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);raw[j]=x;lo[j]=a;hi[j]=x<3?a:a+2;if(++j===N){lastPrime=p;break}}prev=p}if(j!==N)throw Error('sieve');return {lo,hi,raw,lastPrime}}

function localClusters(Q,N,d,C){
 const {lo,hi,raw,lastPrime}=fixture(N);let period=1,small=[],other=[];for(let q of Q)if(period*q<=1e6){small.push(q);period*=q}else other.push(q);let mask=new Uint8Array(period).fill(1);for(let q of small)for(let j=0;j<period;j+=q)mask[j]=0;const allowed=p=>p<=Math.max(...Q)?Q.every(q=>p===q||p%q):!!mask[p%period]&&other.every(q=>p%q);
 function next(cur,j){const a=[];for(let p of cur){let x=p+2*lo[j],y=p+2*hi[j];if(allowed(x))a.push(x);if(y!==x&&allowed(y))a.push(y)}return [...new Set(a)].sort((a,b)=>a-b)}
 let cur=[3],recent=[Int32Array.of(3)],start=0,actual=3,actualStart=3,U=0,collect=null,out=[];
 for(let j=0;j<N&&U<C.length;j++){cur=next(cur,j);actual+=2*raw[j];recent.push(Int32Array.from(cur));let t=j+1,c=C[U];
  if(!collect&&t>=c[0])collect={start,actualStart,L:recent.slice()};
  else if(collect)collect.L.push(Int32Array.from(cur));
  if(collect&&t>=c.at(-1)+d+1&&cur.length===1){out.push({C:c,start:collect.start,end:t,actualStart:collect.actualStart,L:collect.L});collect=null;U++}
  if(cur.length===1){start=t;actualStart=actual;recent=[Int32Array.of(cur[0])]}
 }
 if(U!==C.length)throw Error('cluster');
 return out.map(o=>{
 let {start,end,L,actualStart,C}=o,live=new Set(L.at(-1));for(let i=L.length-2;i>=0;i--){let z=new Set,j=start+i;for(let p of L[i])if(live.has(p+2*lo[j])||live.has(p+2*hi[j]))z.add(p);L[i]=Int32Array.from(z);live=z}
 let ap=actualStart,profiles=[];for(let i=0;i<L.length;i++){if(i)ap+=2*raw[start+i-1];if(L[i].length>1)profiles.push([start+i,ap,[...L[i]].map(p=>(p-ap)/2)])}
 let blocks=[],owner=new Int32Array(end-start).fill(-1),canonical=raw.slice(start,end),last=0;
 for(let t=1;t<L.length;t++)if(L[t].length===1){let x=new Uint8Array(t-last),opts=[];function dfs(i,p){if(i===t){opts.push(x.slice());return}let j=start+i;for(let a of lo[j]===hi[j]?[lo[j]]:[lo[j],hi[j]])if(L[i+1].includes(p+2*a)){x[i-last]=a;dfs(i+1,p+2*a)}}dfs(last,L[last][0]);if(opts.length>1){let v=blocks.length;owner.fill(v,last,t);blocks.push({a:start+last,b:start+t,opts,pos:L[last][0]})}last=t}
 let nodes=Array.from({length:256},()=>null),map=new Map(),memo=new Map(),arity=blocks.map(b=>b.opts.length);
 function node(v,c){if(c.every(x=>x===c[0]))return c[0];let k=v+','+c.join(','),z=map.get(k);if(z!==undefined)return z;z=nodes.length;nodes.push([v,c]);map.set(k,z);return z}
 function source(j){let v=owner[j-start];return v<0?canonical[j-start]:node(v,blocks[v].opts.map(x=>x[j-blocks[v].a]))}
 function apply(x,y){if(x===y)return 0;if(x<256&&y<256)return Math.abs(x-y);if(x>y)[x,y]=[y,x];let key=x*4194304+y,z=memo.get(key);if(z!==undefined)return z;let X=nodes[x],Y=nodes[y],v=Math.min(X?X[0]:Infinity,Y?Y[0]:Infinity),c=Array.from({length:arity[v]},(_,i)=>apply(X&&X[0]===v?X[1][i]:x,Y&&Y[0]===v?Y[1][i]:y));z=node(v,c);memo.set(key,z);return z}
 let supports=new Map();function bad(x,j,F=[]){if(x<256){if(x>1){let k=F.join();if(!supports.has(k))supports.set(k,[j,x,F])}return}let [v,c]=nodes[x],b=blocks[v];for(let k=0;k<c.length;k++){let diff=[];for(let i=0;i<b.opts[k].length;i++)if(b.opts[k][i]!==raw[b.a+i])diff.push(b.a+i);bad(c[k],j,F.concat(diff))}}
 let values=[];for(let j of C){let a=Uint32Array.from({length:d+1},(_,i)=>source(j+i)),b=a.slice(),n=a.length;while(n>1){for(let i=0;i<n-1;i++)b[i]=apply(a[i],a[i+1]);[a,b]=[b,a];n--}bad(a[0],j);values.push([j,a[0]])}
 return {C,start,end,profiles,supports:[...supports.values()],values}
 })
}

const z=localClusters([3,5,7,11,13,61,151],6958000,174,[[5417978,5417980,5417982,5417984],[6957700,6957704,6957712,6957714]]);
if(JSON.stringify(z.map(x=>x.supports.map(y=>y[2])))!=="[[[5417987,5417988]],[[6957866,6957867]]]")throw Error("support");
console.log(z);
```
The actual-reference values in the fixture are used to measure differences and define checksum answers, not as supplied reconstruction inputs. This produces a finite exact certificate and a new answer-alphabet separation; it does not prove indefinite Gilbreath renewal.

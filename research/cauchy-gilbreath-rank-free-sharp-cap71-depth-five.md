# Sharp cap 71 at depth five, without ranks or measured gaps

Extend [the rank-free depth-three cap](https://github.com/eliottcassidy2000/abstract-structures/blob/7cfd18414bcf915f5e277b4417e10f93c8d23009/abstract-concepts/gilbreath-rank-free-cap72-depth-three-witness-cover.md). On the million-half-gap panel from 3 to 16,290,089, a single unindexed chain of **122,188 prime-to-prime jumps**, **39 proper-divisor checks**, and **four additional prime witnesses** certifies the sharp row caps 77,74,73,72,72,71 through depth five. The cap certificate needs neither the indexed parity tape nor exact individual gaps. Sharpness alone uses one local consecutive-prime witness. This is not a binary reset or a proof of the leading wall.

## Why the proof stays local

Advance on the witness chain with gaps at most 146 except at these seven pinned transitions:
```
2010733 2010881
4652353 4652507
7230331 7230479
8421251 8421403
11113933 11114087
13626257 13626407
15203977 15204131
```
A true half-gap at least 74 lies wholly within one of those transitions: any chain prime strictly between its endpoints would contradict consecutiveness. Every marked transition is at most 154, giving the top cap 77 even if some interior primes are omitted. The chain does not certify ranks or require marked transitions to be actual gaps.

For each target row, enumerate all words violating its proposed cap while respecting the already proved caps on proper descendant rows and a nonzero mod-3 residue along a possible prime trajectory. Every resulting word has a raw half-gap at least 74. Pin one such letter inside a marked transition, then all other candidate endpoint values are forced by the word. Kill a placed word either by a verified proper divisor of one named endpoint or by a known prime strictly inside a proposed gap.

At depth five the only forbidden value is 72, since row four already inherits cap 72 from row three. A value 72 in row five requires a row-four parent equal to 72; that parent in turn requires a row-three parent equal to 72. The pullback search therefore starts with 132 four-letter words, extends each one on either side, and keeps only extensions with apex 72. It finds 300 width-five and 596 width-six words. There is no full 77^6 search.

| Depth | Bad words | Distinct placements | Survive the witness chain |
|---:|---:|---:|---:|
|1|2|6|6|
|2|4|24|6|
|3|44|302|48|
|5|596|7004|455|
The same 43 additional arithmetic checks cover all 515 survivors; no minimality is asserted. The word beginning at 3 is handled separately by the known primes 3,5,7,11,13,17,19. A sharp local witness for the whole cap profile is
```
4652353,4652507,4652513,4652521,4652533,4652551,4652567
77 3 4 6 9 8 -> 74 1 2 3 1 -> 73 1 1 2 -> 72 0 1 -> 72 1 -> 71.
```

## Exact replay

The sieve below makes the witness chain reproducible; logically only primality of the selected chain and extra primes and the displayed divisors are used to eliminate candidates. It independently checks the witness for sharpness.

```js
const N=16290089, bad=new Uint8Array(N+1);
for(let p=3;p*p<=N;p+=2)if(!bad[p])for(let q=p*p;q<=N;q+=2*p)bad[q]=1;
const prime=p=>p===2||(p>=3&&p%2===1&&!bad[p]);
const marks=[[2010733,2010881],[4652353,4652507],[7230331,7230479],[8421251,8421403],[11113933,11114087],[13626257,13626407],[15203977,15204131]];
const checks=[[4652347,7],[11113927,11],[15204137,13],[8421247,59],[15203971,19],[8421409,17],[4652515,5],[11114095,5],[13626409,2003],[15204139,103],[4652345,5],[11113925,5],[4652509,17],[11114089,7],[8421245,5],[8421419,0],[13626247,53],[4652531,13],[11114111,1559],[2010883,7],[7230329,223],[8421427,7],[7230485,5],[2010731,317],[4652527,11],[11114107,17],[11114123,0],[4652351,11],[11113931,29],[13626419,23],[4652549,11],[15203959,89],[15203975,5],[15204133,7],[4652519,349],[11114099,191],[8421401,401],[11114129,13],[4652551,0],[11114137,47],[4652561,881],[4652567,0],[13626233,1543]];
const C=[77,74,73,72,72,71],chain=new Set([3]),cts=[];
let pos=3;
for(const [u,v] of [...marks,[N,N]]){
 if(!prime(u)||!prime(v))throw Error("marked primality");
 let c=0;
 while(pos<u){
  let z=Math.min(u,pos+146);
  while(!prime(z))z--;
  if(z<=pos)throw Error("chain");
  pos=z;chain.add(z);c++;
 }
 pos=v;chain.add(v);cts.push(c);
}
if(String(cts)!=="14856,19726,19321,8959,20256,18960,11911,8192"||chain.size!==122189)throw Error("chain count");
const composite=new Set;
for(const [x,d] of checks){
 if(d===0){if(!prime(x))throw Error("prime check");chain.add(x);}
 else{if(x%d||d<=1||d>=x)throw Error("divisor");composite.add(x);}
}
function f(w,through){
 const a=w.slice();
 for(let r=1;r<w.length;r++)for(let i=0;i<w.length-r;i++){
  a[i]=Math.abs(a[i]-a[i+1]);
  if(r<=through&&a[i]>C[r])return -1;
 }
 return a[0];
}
const wheel=w=>[1,2].some(s=>w.every(h=>(s=(s+2*h)%3)!==0));
function words(len,accept){
 const out=[],w=[];
 function rec(){if(w.length===len){
  if(accept(w)&&wheel(w))out.push(w.slice());
  return;
 }
 for(let x=1;x<=77;x++){w.push(x);rec();w.pop();}
 }
 rec();return out;
}
const W=[words(2,w=>f(w,0)>=75),words(3,w=>f(w,1)>=74),words(4,w=>f(w,2)>=73)];
let T=words(4,w=>f(w,3)===72);
if(T.length!==132)throw Error("root");
for(let k=4;k<=5;k++){
 const next=new Map;
 for(const w of T)for(let x=1;x<=77;x++)for(const v of [[x,...w],[...w,x]])
  if(f(v,k-1)===72&&wheel(v))next.set(v.join(),v);
 T=[...next.values()];
 if(T.length!==(k===4?300:596))throw Error("pullback");
}
W.push(T);
const counts=[];
for(const raw of W){
 const seen=new Map;
 for(const w of raw){
  if(Math.max(...w)<74)throw Error("unmarked word");
  for(let i=0;i<w.length;i++)if(w[i]>=74)
   for(const [u,v] of marks)for(let t=u;t+2*w[i]<=v;t+=2){
    const q=[t-2*w.slice(0,i).reduce((a,b)=>a+b,0)];
    for(const h of w)q.push(q.at(-1)+2*h);
    if(q[0]>3&&q.at(-1)<=N&&q.every(x=>x%3))seen.set(q.join(),q);
   }
 }
 counts.push([raw.length,seen.size].join("/"));
 for(const q of seen.values()){
  if(q.some(x=>composite.has(x)))continue;
  if(!q.slice(0,-1).some((a,i)=>{
   for(let x=a+2;x<q[i+1];x+=2)if(chain.has(x))return true;
   return false;
  }))throw Error("uncovered placement "+q);
 }
}
if(String(counts)!=="2/6,4/24,44/302,596/7004")throw Error("coverage");
for(const p of [[3,5,7,11,13,17,19],[4652353,4652507,4652513,4652521,4652533,4652551,4652567]]){
 for(let i=0;i<p.length;i++){
  if(!prime(p[i]))throw Error("local prime");
  if(i)for(let x=p[i-1]+1;x<p[i];x++)if(prime(x))throw Error("local gap");
 }
 const w=p.slice(1).map((q,i)=>(q-p[i])/2);
 for(let i=0;i<=5;i++)if(f(w.slice(0,i+1),0)>C[i])throw Error("head cap");
 if(p[0]!==3&&String(C.map((_,i)=>f(w.slice(0,i+1),0)))!==String(C))throw Error("sharpness");
}
```

Three structural inputs: [exception-cone patches](./heraclitus-gilbreath-localize-exceptional-prime-gap-cones.md) localize the proof without pretending that all interior magnitudes are known; [dynamic factorization](./gilbreath-single-vertex-language-cut-exact-dynamic-factorization.md) suggests retaining only relevant descendants; [minimum cap witnesses](./euler-gilbreath-cap-cover-exact-boundary-crossing-cost.md) separate the sparse chain from rank metadata. The difference here is that both the bad words and the rank-free placement witnesses are finite arithmetic certificates.

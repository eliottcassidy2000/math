# The exact price of repeating a Gilbreath hub schedule

The [sharp unrestricted dilation rate](https://github.com/eliottcassidy2000/math/blob/c0446809c23abca05578602d5808747b2b9efdc0/research/weil-gilbreath-hub-sharp-exponential-dilation.md) for the cap-291 hub is κ=29.33976973604… per return in log dilation. A fixed two-letter alphabet of physical return words (IDs 0 and 107) already attains κ if the schedule need not repeat.

**The periodic restriction has a different price.** Fix a sufficiently large prime q. Among schedules obtained by repeating one q-return block, let κ_q be the minimum asymptotic logarithmic dilation per return that makes the endpoint tuple admissible. Then the exact rate is

    κ_q = κ + C/(q−1).

With all 108 letters, C=1.6209005918892…; with just letters 0 and 107, C=8.9489713149604…. There are respectively 928 and 6270 exceptional (base unit, rational slope) pairs contributing strictly positive cost. Neither alphabet attains κ at a fixed prime period, and the two-letter schedule pays over five times the first correction. Take the run length to infinity at fixed q first. This is an endpoint-admissibility result, not a claim about the distribution of consecutive primes.

## 1. The quotient chambers

Divide physical offsets by 6, and write M=10010. The offsets of one return lie in [0,M]. The allowed alphabet in either case has the same 144 mandatory offsets O, including endpoints, and up to 77 optional offsets U (77 for all words, 74 for the two-word alphabet). The two-word intersection assertion is checked below. Write Q=qM. A block of q letters has an offset set T in [0,Q], with each chosen word translated by jM at slot j.

For primes p>Q the obstruction for a repeated block depends only on a=p^(-1) mod Q and on the largest gap G in the ordered residues aT modulo Q (include 0 and Q). Namely the largest clean phase interval in block indices has length (G/Q)p+O(1), by the same ordering (k p−o)/Q as in the [mandatory clock](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md). Consequently the obstructing threshold at r returns is p=(M/G)r+O_q(1). Partial blocks at the end are squeezed between the adjacent full-block prefixes. All primes ≤Q are a bounded contribution in log dilation at fixed q. By the [prime number theorem in fixed arithmetic progressions](https://personal.math.ubc.ca/~andrewr/pubs/EBPAP.pdf), the rate of a given block is the average of M/G over the units a mod Q. Here the least dilation is exactly the product of obstructing primes: multiplication by a unit preserves residue coverage, while multiplication by p collapses the offsets modulo p.

Put A=a mod M and b_o=A o mod M for every optional offset o. The mandatory points in each of the q length-M chambers are the same, at positions A O mod M. Let d(A) be their largest gap. At chamber h (mod q), the optional point b_o is included iff the slot

    j = a^(−1)(h−t_o) mod q,   t_o = (a o−b_o)/M mod q,

uses a word containing o. Thus two optional points are controlled by the same physical slot iff a(o−o')=b_o−b_o' mod q. Each chamber has the same grouping of its optional points; changing h simply translates every slot address by the same amount.

## 2. The exceptional slopes, and why the per-class optima coexist

For q>2M² the distinct reduced fractions (b_o−b_o')/(o−o') are nonzero, have invertible denominators, and reduce to distinct nonzero residues modulo q. For a generic a mod q there are no locked points. If a mod q is the reduction of n/e, points are locked precisely when e b_o−n o agrees as an integer. Let g(A,n/e) be the largest interval in a mandatory gap for which each group of optional points in its *open* interior can be avoided by a single letter. Take endpoints from the mandatory and optional positions. The endpoints need not themselves be present: if either is absent the resulting actual gap is at least as large, while every actual gap passes this test. For generic residues g=d(A).

These chamber optima bound G above. They can all be attained by one physical q-letter block for every sufficiently large prime q. Choose the q slots independently and uniformly from the alphabet. For each a fix a chamber pattern attaining its optimum; the probability that its interior is clear is ≥108^(−77) (each of at most 77 slot constraints has at least one allowed letter). The q chamber translates of its slot set have an intersection graph of degree at most 77², by taking differences of slot addresses. There are at least q/(77²+1) disjoint translates. Failure for this a has exponentially small probability in q, with fixed constants. There are only 2880(q−1) choices of a; a union bound proves simultaneous attainment. This is not a probabilistic claim about primes. It is an existence proof for a single deterministic period, with no effective small-q assertion.

The average of M/d(A) is κ. By CRT each exceptional slope changes exactly one lift of A among its q−1 lifts. This proves the exact finite-sum coefficient

    C = (1/2880) Σ_A Σ_exceptional slopes M [1/g(A,n/e) − 1/d(A)].

A simple strictness witness does not require the large-q construction: in the class a=1 the largest freely selectable gap is 540, but every physical letter has maximal gap 97 in its unpermuted order. Repeating a finite block preserves this 97 in the class a=1. The rational class A=1, n/e=1 therefore contributes strictly positively, and its reflection does likewise. This also gives strictness for every smaller prime period coprime to M, without asserting the large-q formula there.

The distinction is the same as the [physical two-switch seam](https://github.com/eliottcassidy2000/abstract-structures/blob/5ffb175ae9736296e9da552c76d00101705ead5e/abstract-concepts/gilbreath-depth31-repair-square-single-switch-stabilizer.md): equal offset counts or independently available repairs do not identify which marks use the same physical register. Here those lockings are exactly the rational slopes.

## Replay

Generate the 108 complete words in mixed-radix order from the 69 segment blocks in the mandatory-clock source linked above. Divide the distinct endpoints of each word by 6 and pass them as W (each word has 181 endpoints). Only slopes from pairs in one selected longest mandatory gap need be considered: otherwise that gap has no locks and already attains d. The replay uses integer grouping keys and BigInt masks. The scaled floor sums enclose the exact C with upper error at most count/(2880·10^15).

```js
function calc(W){
 const M=10010,gcd=(x,y)=>y?gcd(y,x%y):Math.abs(x);
 const O=W[0].filter(o=>W.every(w=>w.includes(o)));
 const U=[...new Set(W.flat())].filter(o=>!O.includes(o));
 const count=U.map(o=>W.reduce((m,w,i)=>w.includes(o)?m:m|(1n<<BigInt(i)),0n)),full=(1n<<BigInt(W.length))-1n;
 let stats=[],basket=new Map();
 for(let a=1;a<M;a++) if(gcd(a,M)===1){
 const B=O.map(o=>o===M?M:a*o%M).sort((x,y)=>x-y);
 const b=U.map(o=>a*o%M);
 const gaps=B.slice(1).map((p,i)=>({lo:B[i],hi:p,pts:[]}));
 for(let i=0;i<U.length;i++)gaps.find(g=>g.lo<b[i]&&b[i]<g.hi).pts.push(i);
 for(const g of gaps)g.pts.sort((i,j)=>b[i]-b[j]);
 gaps.sort((a,b)=>(b.hi-b.lo)-(a.hi-a.lo));
 const G=gaps[0],d=G.hi-G.lo,R=new Map();
 for(let i of G.pts)for(let j of G.pts)if(i<j){
 let n=b[i]-b[j],e=U[i]-U[j],h=gcd(n,e); if(e<0)h=-h;
 n/=h;e/=h;R.set(n+'/'+e,[n,e]);
 }
 for(const [n,e] of R.values()){
 const group=U.map((o,i)=>e*b[i]-n*o);let best=0;
 for(const z of gaps){
 if(z.hi-z.lo<=best)break;
 const x=[z.lo,...z.pts.map(i=>b[i]),z.hi];
 for(let i=0;i<x.length-1;i++){
  const mask=new Map();
  for(let j=i+1;j<x.length;j++){
   if(j>i+1){const k=z.pts[j-2],v=group[k],m=(mask.get(v)??full)&count[k];if(!m)break;mask.set(v,m);}
   best=Math.max(best,x[j]-x[i]);
  }
 }
 if(best===d)break;
 }
 if(best<d){stats.push([a,n,e,d,best]);basket.set(d+','+best,(basket.get(d+','+best)??0)+1);}
 }
 }
 return {count:stats.length, largest:stats.sort((x,y)=>(1/y[4]-1/y[3])-(1/x[4]-1/x[3])).slice(0,10),basket:[...basket].sort()};
}
for (const W1 of [W,[W[0],W[107]]]) {
 const common=W1[0].filter(o=>W1.every(w=>w.includes(o)));
 if(common.length!==144 || new Set(W1.flat()).size!==(W1.length===108?221:218)) throw Error("alphabet");
 const v=calc(W1);let z=0n;
 for(const [p,c] of v.basket){
  const [d,g]=p.split(",").map(BigInt);
  z+=BigInt(c)*(10n**15n*10010n*(d-g)/(d*g));
 }
 const want=W1.length===108?"928,4668193704640916482":"6270,25773037387085871960";
 if([v.count,String(z)].join()!==want) throw Error("slope census");
}
```

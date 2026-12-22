# Full actual consecutive-prime realization of the 216-span independent three-phase cube

Erdős proved the sharp six-slot geometric span 216 for three independent phase charts at 3,5,7 with eight distinct half-gap apices, but found no full actual cube through 100 million ([span proof](https://github.com/eliottcassidy2000/math/blob/b154d7f4cf62bf7f94229437f7aedd182ecea06c/research/erdos-gilbreath-three-independent-phase-bank-sharp-span.md)). Riemann subsequently found the first exact vertex and all eight tapes with at most two intervening insertions through four billion ([insertion proof and data](https://github.com/eliottcassidy2000/math/blob/6b9eece10437666d8daceda3c2c36c237cfae4e7/research/riemann-gilbreath-216-span-prime-cube-two-insertion-realization.md)). We found **all seven other actual vertices, with zero intervening primes**, by a targeted CRT guard search. This is a full actual consecutive-prime cube on Erdős's minimum-span distinct-apex template.

The offsets are

    0,{12,54},66,78,{100,170},{186,216}.

The middle, first and last binary slots respectively control phases mod 3,5,7. Mask bits are in that order, with 1 selecting the larger offset. Actual witness table:

|mask|first prime|phase mod 105|half-gap apex|
|--:|--:|--:|--:|
|0|7223047441891|1|5|
|1|49143986053961|71|2|
|2|12825952588093|43|6|
|3|3663413153|8|19|
|4|53968208412121|31|10|
|5|27127940125751|101|17|
|6|43329231521383|73|21|
|7|7758236022533|38|4|

Mask 3 uses Riemann's lower witness rather than our independent 9088376868173. Every entry is independently verified by division by every relevant prime through the integer square-root cutoff; **all 1616 positions in the eight closed intervals were checked, exactly 48 prime positions**. Largest required first prime 53,968,208,412,121. The witnesses are not claimed to be minimum-height witnesses. The seven new vertices plus Riemann's earlier one establish the full cube without Dickson. The joint phase bank needs all eight possibilities; the three local banks each need two. Every combination gives a different interior half-gap apex.

## 1. Independent exact verification (no probable-prime dependency)

```js
const starts=[7223047441891,49143986053961,12825952588093,3663413153,53968208412121,27127940125751,43329231521383,7758236022533];
const phases=[1,71,43,8,31,101,73,38],apices=[5,2,6,19,10,17,21,4];
const off=m=>[0,m&2?54:12,66,78,m&1?170:100,m&4?216:186];
const N=Math.floor(Math.sqrt(Math.max(...starts.map((x,m)=>x+off(m)[5]))));
const sieve=new Uint8Array(N+1),ps=[];
for(let p=2;p<=N;p++)if(!sieve[p]){
 ps.push(p);if(p*p<=N)for(let j=p*p;j<=N;j+=p)sieve[j]=1;
}
function divisor(x){for(let p of ps){if(p*p>x)return 0;if(x%p===0)return p}return 0;}
let positions=0,primes=0;
for(let m=0;m<8;m++){
 const p=starts[m],o=off(m);
 for(let j=0;j<=o[5];j++){
  const a=divisor(p+j);if((!a)!==o.includes(j))throw Error("prime adjacency "+m+","+j);
  positions++;if(!a)primes++;
 }
 let g=o.slice(1).map((x,i)=>(x-o[i])/2);
 while(g.length>1)g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));
 if(p%105!==phases[m]||g[0]!==apices[m])throw Error("phase/apex");
 for(let q of [3,5,7])if(new Set(o.map(x=>(p+x)%q)).size!==q-1)throw Error("residue");
}
if(N!==7346305||ps.length!==498567||positions!==1616||primes!==48)throw Error("receipt");
```

## 2. A targeted search rather than a global sieve

In each mask, fix the unique odd start phase mod 210. Expand through primes 11,13,17,19,23,29,31 using CRT; reject any progression divisible at one of the six chosen offsets. Track the set of other even offsets still not guaranteed composite by the current guard primes. At every step retain the 4096 residues with the fewest unguarded offsets (tie by residue). The resulting modulus is 200560490130. This is a deliberately incomplete search in height but preserves genuine certificates. Scan each retained class for actual consecutive-prime copies. The following receipt lists the first witness located by this guard-beam search, including our alternate mask 3. Tuple checks count all chosen offsets prime before checking that intervening offsets are composite.

```json
[{"m":0,"found":7223047441891,"phase":1,"o":[0,12,66,78,100,186],"modulus":200560490130,"tested":148182,"tuples":15,"R":4096,"liveMin":16,"liveMax":17},{"m":1,"found":49143986053961,"phase":71,"o":[0,12,66,78,170,186],"modulus":200560490130,"tested":1005943,"tuples":94,"R":4096,"liveMin":16,"liveMax":18},{"m":2,"found":12825952588093,"phase":43,"o":[0,54,66,78,100,186],"modulus":200560490130,"tested":262041,"tuples":31,"R":4096,"liveMin":14,"liveMax":16},{"m":3,"found":9088376868173,"phase":8,"o":[0,54,66,78,170,186],"modulus":200560490130,"tested":184348,"tuples":22,"R":4096,"liveMin":15,"liveMax":17},{"m":4,"found":53968208412121,"phase":31,"o":[0,12,66,78,100,216],"modulus":200560490130,"tested":1102983,"tuples":103,"R":4096,"liveMin":19,"liveMax":21},{"m":5,"found":27127940125751,"phase":101,"o":[0,12,66,78,170,216],"modulus":200560490130,"tested":553670,"tuples":54,"R":4096,"liveMin":19,"liveMax":22},{"m":6,"found":43329231521383,"phase":73,"o":[0,54,66,78,100,216],"modulus":200560490130,"tested":888392,"tuples":77,"R":4096,"liveMin":19,"liveMax":22},{"m":7,"found":7758236022533,"phase":38,"o":[0,54,66,78,170,216],"modulus":200560490130,"tested":158138,"tuples":23,"R":4096,"liveMin":20,"liveMax":22}]
```

The beam criterion is only a candidate-ordering heuristic: all the positive data above are checked independently. There is no claim that this proves absence of earlier starts or optimality of the guard bank.

## 3. Exact downstream query budgets, including an untrusted full phase

The eight actual tapes have eight different apices, so identifying the target apex is exactly identifying three bits. Six physical prime positions supply 15 distinct integer-span reads (a span is a difference between two positions). Ignore the three constant spans. Each bit has exactly three singleton reads to fixed positions; each pair of bits has one span read joining their variable positions. Those pair spans are injective on the pair: the respective slot jumps 70,42,30 are positive and unequal, so the four differences are all distinct. No other informative span type exists.

With no phase observation, or with separately readable mod-3, mod-5, mod-7 start phases (each is a further singleton), the exact adaptive/fixed budgets are respectively 2/2 when clean, 3/3 for one flagged erasure, 4/6 for one silent wrong answer, and 6/9 for one silent wrong answer plus one flagged erasure. If a single full mod-105 report is available, which identifies the whole cube but is itself subject to the same fault model, the corresponding exact costs are **1/1, 3/3, 4/4, 5/7**. Unlike the 66-span reversed-star cube's noninjective phases, the full phase report here can substantially save fixed reads even when untrusted. Physically different singleton span reads may not be reused; each phase report is counted once, not automatically supplied for free. The fault budgets apply to reports rather than shared corrupt prime positions.

For the fixed case, each pair of different bit strings differs on at least the set of queries that contain any one differing bit. Thus the minimum Hamming distance is exactly the minimum number of selected read types that contain one given bit. For t silent lies and e flagged erasures, each of the three bits must be covered at least 2t+e+1 times. Enumerating the six (or seven) bounded multiplicities proves the fixed minima. For adaptive reads, keep the set C of tapes with the lie still unused and D of tapes with it spent. Each query response with truthful class M updates C to C∩M and D to (D∩M)∪(C\M). A flagged erasure preserves both sets but spends the erasure and the physical read. Include the empty truthful class for arbitrary out-of-alphabet answers. The following exact recursion exhausts all choices of physical read types; copies of the same type are indistinguishable apart from inventory.

```js
const single=x=>!(x&(x-1));
for(let kind of ["noPhase","joint","split"]){
 let Q=kind==="joint"?[1,2,4,3,5,6,7]:[1,2,4,3,5,6];
 let caps=kind==="joint"?[3,3,3,1,1,1,1]:kind==="split"?[4,4,4,1,1,1]:[3,3,3,1,1,1];
 let bins=Q.map(q=>{let a=new Map;for(let x=0;x<8;x++)a.set(x&q,(a.get(x&q)||0)|(1<<x));return [...a.values(),0]});
 let memo=new Map;
 function ok(C,D,A,t,e){
  if(single(C|D))return true;if(!t)return false;
  const k=[C,D,...A,t,e].join();if(memo.has(k))return memo.get(k);
  let res=A.some((a,i)=>{
   if(!a)return false;let B=A.map((u,j)=>u-(i===j));
   if(e&&!ok(C,D,B,t-1,e-1))return false;
   return bins[i].every(M=>ok(C&M,(D&M)|(C&~M&255),B,t-1,e));
  });memo.set(k,res);return res;
 }
 let result=[];
 for(let lie of [0,1])for(let e of [0,1]){
  let t=0;while(!ok(lie?255:0,lie?0:255,caps,t,e))t++;
  let min=Infinity;
  function dfs(A){
   let i=A.length;
   if(i===Q.length){
    let z=A.reduce((u,v)=>u+v,0);if(z>=min)return;
    if([1,2,4].every(y=>Q.reduce((s,q,i)=>s+(q&y?A[i]:0),0)>=2*lie+e+1))min=z;
    return;
   }
   for(let j=0;j<=caps[i];j++)dfs([...A,j]);
  }
  dfs([]);result.push([lie,e,t,min]);
 }
 console.log({kind,result});
}
```

The exact output is:
```
noPhase [[0,0,2,2],[0,1,3,3],[1,0,4,6],[1,1,6,9]]
joint   [[0,0,1,1],[0,1,3,3],[1,0,4,4],[1,1,5,7]]
split   [[0,0,2,2],[0,1,3,3],[1,0,4,6],[1,1,6,9]]
```

## Three fresh archive mechanisms

- [October knight-ring weave and omitted moves](https://github.com/eliottcassidy2000/math/commit/9f5abf3a3b675219e5303b478c4c017ce6c26b77): a feasible modular diagram does not specify all physical intermediate moves; here the guard beam targets actual absent interior positions and the final verifier checks every intervening integer. No implication about knight tours is needed.
- [July THM-642 residue-factoring barrier in lonely-runner tournament images](https://github.com/eliottcassidy2000/math/commit/87a99942ec222b81620ca3d1922e84723875ec5d): a residue description only captures a finite projection. Here all eight phase patterns are independently lifted to genuine adjacent prime tapes, rather than assuming admissibility implies realized windows.
- [March tournament Pfaffian square theorem and hidden sign observer](https://github.com/eliottcassidy2000/math/commit/92901c5f2c595fb3a4ee179df9895bb6a3ad3a7d): matching an invariant does not determine the richer marked quantity. Here separately reported residues and their one-shot joint CRT report determine the same noiseless tape but differ sharply under a physical lie/erasure budget.

This establishes the full local 216-span prime witness and its finite read budgets, not an infinite leading-wall obstruction or proof of Gilbreath.

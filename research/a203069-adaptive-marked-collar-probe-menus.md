# Adaptively certifying both A203069 collars

The [fixed probe menus](https://github.com/eliottcassidy2000/math/commit/7d37e28afe555d8930c6b52dc89a056b224d9d94) maximize the fraction of tuple-admissible wheel classes giving explicit prime divisors for both p−36 and p−34. [Euler's growing-cutoff calculation](https://github.com/eliottcassidy2000/math/commit/611209bf6c632befe0d53fc07d65486d84290b3e) concerns a fixed full wheel. Here the prime tested next can depend on the labeled outcomes so far, with a fixed worst-case count k of additional distinct prime probes. As in the fixed model, this is local coverage, not a probability theorem for actual prime tuples. It only models the result of each probe (left hit, right hit, neither); revealing the full allowed residue at a probed prime supplies only independent auxiliary randomness, which cannot improve a finite expected-success maximum.

## Finite reduction, with no assumed prime cutoff

For every prime q, condition on the eleven core residues avoiding zero, so the outcomes at distinct primes are independent. For q>7 write n_q for the number of allowed residues. Left and right hits occupy distinct singleton residues when they exist, and otherwise do not occur. In a type of probe (left only, right only, both), order probes by decreasing hit probability per permitted label. A stronger probe simulates any weaker one of the same type: retain its hit with probability n_strong/n_weak, independently, and replace any rejected hit by a miss. A retained hit is backed by the simulated strategy's physical probe, so both labels in the virtual transcript guarantee two real certificates.

For any k, retain just the strongest k available probes of each type. Simulate an arbitrary depth-k strategy, answering each virtual query using the *weakest unused retained probe of its type that is at least as strong*. This never gets stuck. To see this for each type, take any realized prefix of at most k distinct virtual requests. A matching to the strongest k resources exists (the i-th strongest request has rank at least i in the full list, so matches the i-th strongest resource). The weakest-feasible greedy matches that prefix too: take any matching of the prefix, and for the first request give it the weakest resource it can use. If that resource was already reserved for another request, swap the two, since the displaced resource is stronger. Iterate. The greedily sorted outcome depends only on the realized prefix, not on knowing future queries.

Conditionally independent fresh probes plus independent thinning reproduce the virtual outcome law. Thus the finite simulation attains at least the virtual success rate. Its randomization cannot beat the best deterministic decision tree in the retained set; conversely a retained tree is allowed in the full set. It follows that the finite optimization is exact. If one collar is already hit the best continuation simply tests unused probes in descending probability of hitting the other, since the miss probabilities multiply.

For this core the single-type lists are {17,23} for the left and {13} for the right. The both-type list starts 11,19 and then includes every prime from 29 on. The finite state needs the remaining probe set, the number of reads left, and the subset of the two labels observed. Its value is computed in integer counts: for a remaining set R, use the denominator ∏_(q∈R)n_q. Choosing q combines the three successor numerators with weights n_q−a_q−b_q, a_q, b_q.

## Exact comparison

| k | Optimal fixed | Optimal adaptive | An optimal initial probe |
|---:|---:|---:|---:|
| 2 | 1/9 | 10/63 | 11 |
| 3 | 7/36 | 61/252 | 11 |
| 4 | 16/63 | 47/162 | 11 |
| 5 | 163/567 | 14647/45360 | 11 |
| 6 | 898/2835 | 824297/2358720 | 11 |
| 7 | 62527/181440 | 2016667/5443200 | 11 |

For two reads the mechanism is literal: test 11; use 13 if the left site hit, or 17 if the right site hit. The two branches contribute 1/9 and 1/21. In contrast, a label-blind response at 11 (only “one of the sites hit”) cannot attain this gain. Even granting success whenever the probes physically hit both sites regardless of whether the algorithm can certify them, the pooled first read gives no gain at k=2: if the first probe is two-type and reports a hit, the two labels are equally likely, and testing either single-type or both-type gives exactly the corresponding fixed two-probe success probability. If the first probe is single-type, its positive branch already has a known label and the same conclusion holds. After a miss, a single remaining odd prime cannot hit both.

The model charges one unit per prime probe and does not charge for the size of the modulus, the bit cost of division, or the prior eleven-core tests.

## Exact replay

```js
const H=[-30,-28,-24,-18,-16,-10,-6,-4,0,6,12];
const primes=[];for(let p=2;p<=300;p++)if(primes.every(q=>p%q))primes.push(p);
const list=primes.filter(q=>q>7).map(q=>{
 const U=Array.from({length:q},(_,r)=>r).filter(r=>H.every(h=>(r+h)%q!==0));
 return [q,U.length,+U.includes(36%q),+U.includes(34%q)];
});
function solve(k){
 const rows=list.filter(r=>r[2]+r[3]===1).concat(list.filter(r=>r[2]+r[3]===2).slice(0,k)).sort((a,b)=>a[0]-b[0]);
 const all=(1<<rows.length)-1, den=[1n], memory=new Map();
 for(let m=1;m<=all;m++){const j=31-Math.clz32(m&-m);den[m]=BigInt(rows[j][1])*den[m^(1<<j)];}
 function value(t,m,s){
  if(s===3)return [den[m],[]];
  if(!t||!m)return [0n,[]];
  const key=(t<<rows.length+2)+(m<<2)+s;if(memory.has(key))return memory.get(key);
  let best=-1n,w=[];
  for(let j=0;j<rows.length;j++)if(m>>j&1){
   const [q,n,a,b]=rows[j],r=m^(1<<j);
   const z=BigInt(n-a-b)*value(t-1,r,s)[0]+BigInt(a)*value(t-1,r,s|1)[0]+BigInt(b)*value(t-1,r,s|2)[0];
   if(z>best){best=z;w=[q];}else if(z===best)w.push(q);
  }
  const out=[best,w];memory.set(key,out);return out;
 }
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 const [num,first]=value(k,all,0), f=gcd(num,den[all]);
 let spine=[], m=all;
 for(let t=k;t>1;t--){const [n,qs]=value(t,m,0);const q=qs[0],j=rows.findIndex(x=>x[0]===q);if(n===0n)break;spine.push(q);m^=1<<j;}
 return [k,(num/f)+'/'+(den[all]/f),first,spine];
}
const results=Array.from({length:8},(_,i)=>solve(i+2));
if(JSON.stringify(results.map(x=>x[1]))!==JSON.stringify(["10/63","61/252","47/162","14647/45360","824297/2358720","2016667/5443200","33821891/87091200","1176812561/2911334400"]))throw Error("unexpected adaptive costs");
console.log(results);
```

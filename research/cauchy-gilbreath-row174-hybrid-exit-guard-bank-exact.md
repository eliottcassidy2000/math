# The fixed-eight-panel hybrid boundary needs exactly 887,025 tests

[Littlewood's hybrid strategy](https://github.com/eliottcassidy2000/math/blob/ff57947e44b61d86949e3e382db1669d6cc8dea0/research/littlewood-row174-one-erasure-finite-exit-guard-panel.md) gives an online one-erasure bank of 887,031 prime tests. Keeping its same two-mode certificate, the **exact optimum is 887,025 tests**, with precisely four size-optimal banks. Each has largest prime **49,649,381**. This is a small tightening of the constructive bound, not a global result near the 20-test lower bound.

## Precisely which requirement is optimized

Keep all eight primes Q={3,5,7,11,13,61,809,5897}. If any added guard is erased, Q is intact, so use [Erdős's zero-delay certificate](https://github.com/eliottcassidy2000/math/blob/8f1104324e219c1c00a11b5f28012a0d5bfa43cf/research/erdos-gilbreath-eight-optimal-primes-zero-delay-row174.md). If a baseline Q test is erased, require an outside guard on each mixed-composite exit from the full prime-power envelope with at most one distinct divisor in Q. If the exit has two Q divisors it already remains blocked. This stronger guard condition may demand tests for a state that the chosen erasure could never reach, or for an exit whose row already cools. The result does not rule out better unrestricted banks.

The first-exit guard implies every tape surviving case two stays in the [all-prime-powers zero-delay language](https://github.com/eliottcassidy2000/math/blob/9fa4e53a97c2ba71090e1215384f19adb7c8396b/research/nemenyi-row174-all-prime-powers-zero-delay.md). Both cases therefore certify every stopping prefix, independently of which test is lost, and force the final endpoint without taking it as an input. Unlike the [symmetric 967,350-test envelope](https://github.com/eliottcassidy2000/math/blob/c273c75abffb2731c4a99505491f1ba4205765aa/research/cauchy-gilbreath-row174-prime-power-envelope-erasure-bank.md), this requirement does not double-guard every exit: the tests in Q already prove row 174 when an outside test is missing.

## The residual graph is five stars

Strip all factors from Q, retaining **distinct** outside primes, including singleton supports whose cofactor is an outside prime power rather than necessarily an outside prime. The one-option clauses force 887,012 distinct outside guards. Delete every clause already hit by those forced guards, and deduplicate. Exactly eleven clauses survive, all pairs:

- 6607 joined to 9931, 10259, 15199, 17189, and 18061;
- 7669 joined to 14759 and 19163;
- 14627 joined to 9721 and 9929;
- 7079 joined to 15013;
- 9421 joined to 15773.

The five components are vertex-disjoint, so each costs one further guard. The first three choices must be their centers (a single leaf cannot cover a multi-edge star); either endpoint works on each isolated edge. Hence there are four optimum banks, of size 8+887012+5. Their largest prime is already among the forced guards, since the boundary exit 148,948,143 has factors 3 and 49,649,381. The surviving clause `[6607,9931]` comes from 65,614,117, for example; the generator returns a source exit for every residual pair.

This uses the [marked fixed-fiber ledger](https://github.com/eliottcassidy2000/math/blob/3b99c9b7b035eb3e504d85c860bd09127450eb78/research/erdos_straus_exact_logarithmic_first_type_ii_rows_20261214.md) to distinguish first exits from arbitrary distant multiples, the [dyadic near-saturation budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/dyadic-slack-path-packing.md) to keep marked shortfalls instead of only their count, and [partner-preserving page gluing](https://github.com/eliottcassidy2000/math/blob/e0fd6b907640a40f69a58554ed16b7ccc2c5a016/research/erdos600_reverse_packet_matching_and_cut_separation_20261214.md) to solve a named residual cover after paying the forced anchors.

## Exact replay

```js
function boundary(){
const N=8388608,B=164310829, S=new Uint16Array((B+1)>>1),P=new Int32Array(N+1);
for(let p=3;p*p<=B;p+=2)if(!S[p>>1])for(let n=p*p;n<=B;n+=2*p){const j=n>>1;if(!S[j])S[j]=p;}
let z=0;for(let p=3;p<=B&&z<=N;p+=2)if(!S[p>>1])P[z++]=p;
if(z!==N+1||P[N]!==148948157)throw Error("sieve");
const Q=new Set([3,5,7,11,13,61,809,5897]),forced=new Set(),pending=[];let skipped=0;let max=0,witness=null,m=0,live=0,peak=1,one=false,sum=3,maxReach=3;
let curr=[0],next=[];
function put(x,i){
 const n=P[i]+x;if(n<3||n>B)throw Error("candidate range");
 const p=S[n>>1];let r=0,q=0;
 if(p){r=n;do{r/=p;}while(r%p===0);if(r!==1)q=S[r>>1]||r;}
 if(q){
  ++m;let z=n,inside=0,out=0,t=0;
  while(z>1){const f=S[z>>1]||z;if(Q.has(f))inside++;else{t++;out=f;}do{z/=f;}while(z%f===0);}
  if(inside>=2)skipped++;
  else if(t===1)forced.add(out);
  else if(t>=2)pending.push(n);
  else throw Error("guard impossible");
  return;
 }
 if(!next.length||x!==next.at(-1))next.push(x);
 maxReach=Math.max(maxReach,n);
}
for(let i=1;i<=N;i++){
 const g=(P[i]-P[i-1])/2, d=g<3?0:4*(((g-3)&2)?-1:1);
 sum+=2*g+Math.max(0,d);
 for(const x of curr){put(x+Math.min(0,d),i);if(d)put(x+Math.max(0,d),i);}
 if(!next.includes(0))throw Error("lost actual");
 if(next.length>1)live++;peak=Math.max(peak,next.length);
 [curr,next]=[next,curr];next.length=0;
}
if(sum!==B)throw Error("bound");

const clauses=new Map();
for(const n of pending){let z=n,f=[],done=false;
 while(z>1){const q=S[z>>1]||z;if(forced.has(q)){done=true;break;}if(!Q.has(q))f.push(q);do{z/=q;}while(z%q===0);}
 if(!done){const k=f.join();if(!clauses.has(k))clauses.set(k,n);}
}
const C=[...clauses].map(([f,n])=>[f.split(",").map(Number),n]).sort((a,b)=>a[0].length-b[0].length);
const minimal=[];for(const c of C)if(!minimal.some(d=>d[0].every(p=>c[0].includes(p))))minimal.push(c);
let best=null;
function hit(cl,chosen){
 if(!cl.length){if(!best||chosen.length<best.length||(chosen.length===best.length&&Math.max(...chosen)<Math.max(...best)))best=chosen;return;}
 if(best&&chosen.length>=best.length)return;
 for(const p of cl[0][0])hit(cl.filter(c=>!c[0].includes(p)),[...chosen,p]);
}
hit(minimal,[]);
max=0;for(const p of forced)max=Math.max(max,p);for(const p of best)max=Math.max(max,p);
return {N,B,peak,live,edges:m,forced:forced.size,pending:pending.length,remaining:C.length,minimal,best,bank:Q.size+forced.size+best.length,max,skipped};
}
const r=boundary();
if(r.bank!==887025||r.forced!==887012||r.remaining!==11||r.minimal.length!==11||r.max!==49649381||
r.best.join()!=="6607,7079,7669,14627,9421")throw Error(JSON.stringify(r));
console.log(r);
```

To materialize one bank from the replay, also return `[...Q,...forced,...best].sort((a,b)=>a-b)`. The sieve and actual prime tape generate the bands and a convenient offset origin; the guard definition itself depends only on the arrival bands and the prime/power predicate.

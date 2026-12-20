# A smaller online one-erasure bank from the prime-power boundary

For the original first 8,388,608 coarse half-gap bands anchored at 3, there is a fixed bank of **967,350 prime tests**, all at most **49,649,381**, that certifies row 174 at **every** stopping prefix against any one whole-test erasure. It uses no lookahead or supplied endpoint. At the final stop it also forces 148,948,157. This is an explicit upper bound, not an estimate of the global optimum and not a solution of the infinite conjecture.

[Neményi's zero-delay replay](https://github.com/eliottcassidy2000/math/blob/9fa4e53a97c2ba71090e1215384f19adb7c8396b/research/nemenyi-row174-all-prime-powers-zero-delay.md) certifies the larger language in which every visited position can be a prime or any odd prime power, with mixed bases allowed. [Hadamard's early-wall check](https://github.com/eliottcassidy2000/math/blob/a0cac6568caff6ce4fddded924e47c09b08005d1/research/hadamard-gilbreath-row174-one-erasure-zero-lookahead.md) covers its first 174 cones, and [Euler's closed-block analysis](https://github.com/eliottcassidy2000/math/blob/a2ecf3e29b49a449abe66868f63c1d2c0041fb64/research/euler-row174-all-prime-powers-row51-confluence.md) verifies the full-stop closure. My separate open-block replay agreed: 679 audited open stops and 2,620 local combinations, including early stops, gave no discrepancy at the checked right-edge depth (174 when available, the deepest nonempty row earlier). This audit complements rather than replaces the early wall and full-stop sources above.

## First exit gives a fixed two-factor bank

Build the forward graph accepting exactly primes and odd powers of primes. For every reachable state and each allowed next band member, consider its proposed next odd position. Call it a boundary exit if the position has at least two distinct prime factors. Put the two smallest distinct factors of every boundary exit into the bank. Even if any one bank test is erased, a candidate tape cannot leave the prime-power graph: at its first exit it would hit both tests associated with that mixed composite, one of which is still present. Thus the surviving paths at every stop lie inside the already certified enlarged language. This argument works with one fixed bank and does not use the erased test's name or a supplied endpoint.

The replay counts 7,135,648 boundary exit proposals (counting multiple incoming proposals if present). Of these 4,926,051 have at least three distinct factors. The maximum selected prime is forced by the boundary exit 148,948,143 = 3 × 49,649,381 at layer 8,388,606.

**The bank is inclusion-minimal, indeed unique smallest, for the stronger requirement of marking at least two factors of *every* exit from the full prime-power graph.** Every selected prime occurs in an exit with exactly two distinct factors, so any pointwise boundary guard has to include it. All the remaining exits have at least two of those forced primes. This is deliberately not a claim that every one of these tests is needed for row 174: a real certifier may allow a mixed composite that cools, or rule out the precursor of an exit under that erasure. The next reduction should allow demonstrably harmless exits rather than extract more optimally from the same fully closed envelope.

## Archive transfer

- [Erdős–Straus first-hit ledger](https://github.com/eliottcassidy2000/math/blob/3b99c9b7b035eb3e504d85c860bd09127450eb78/research/erdos_straus_exact_logarithmic_first_type_ii_rows_20261214.md): certify a guard at the first arithmetic exit, not merely at a terminal state.
- [Guarded computation](https://github.com/eliottcassidy2000/math/commit/fff9930459e1c9ab223e63611e0635954f6c2209): pay for explicitly preserving the guard between blocks. Here the guard is an actual two-factor clause, and its cost is intentionally larger than the weaker binary-row objective.
- [Reverse page-partner ledger](https://github.com/eliottcassidy2000/math/blob/e0fd6b907640a40f69a58554ed16b7ccc2c5a016/research/erdos600_reverse_packet_matching_and_cut_separation_20261214.md): retain named attachment alternatives under gluing. A two-factor exit supplies an individually forced pair, while a three-factor exit has several possible guards.

## Exact census replay

The smallest-factor table is a finite sieve on this fixed fixture. The true prime array supplies reference coordinates and the band labels, not an extra observation. The largest possible endpoint from upper bands is checked to be 164,310,829. To recover the bank itself, return `[...forced].sort((a,b)=>a-b)` in the result.

```js
function boundary(){
const N=8388608,B=164310829, S=new Uint16Array((B+1)>>1),P=new Int32Array(N+1);
for(let p=3;p*p<=B;p+=2)if(!S[p>>1])for(let n=p*p;n<=B;n+=2*p){const j=n>>1;if(!S[j])S[j]=p;}
let z=0;for(let p=3;p<=B&&z<=N;p+=2)if(!S[p>>1])P[z++]=p;
if(z!==N+1||P[N]!==148948157)throw Error("sieve");
const Q=new Set(),counts=new Map(),forced=new Set(),multi=[];let max=0,witness=null,m=0,live=0,peak=1,sum=3,maxReach=3;
let curr=[0],next=[];
function put(x,i){
 const n=P[i]+x;if(n<3||n>B)throw Error("candidate range");
 const p=S[n>>1];let r=0,q=0;
 if(p){r=n;do{r/=p;}while(r%p===0);if(r!==1)q=S[r>>1]||r;}
 if(q){
  ++m;Q.add(p);Q.add(q);let v=r;do{v/=q;}while(v%q===0);if(v===1){forced.add(p);forced.add(q);}else multi.push(n);if(q>max){max=q;witness={i,n,p,q};}
  if(r===q)counts.set(p,(counts.get(p)??0)+1);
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
let remaining=0,rules=[];
for(const n of multi){
 let z=n,ct=0;while(z>1){let a=S[z>>1]||z;if(forced.has(a)&&++ct===2)break;do{z/=a;}while(z%a===0);}
 if(ct<2){remaining++;if(rules.length<15)rules.push(n);}
}
return {N,B,peak,live,edges:m,bank:Q.size,forced:forced.size,multi:multi.length,remaining,rules,max,witness,maxReach,final:curr.map(x=>P[N]+x)};
}
const q=boundary();
if(q.peak!==2||q.live!==327015||q.edges!==7135648||q.bank!==967350||q.forced!==q.bank||
 q.multi!==4926051||q.remaining!==0||q.max!==49649381||q.final.join()!=="148948157")
 throw Error(JSON.stringify(q));
console.log(q);
```

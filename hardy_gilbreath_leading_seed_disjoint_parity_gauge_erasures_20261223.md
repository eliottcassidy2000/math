# Leading Gilbreath seed from disjoint parity-gauge erasure blocks

2026-12-23. The correlated interval transport note (6b8bb2cf) and Euclid's overlapping-span Johnson slices (56595529) give a new local erasure construction on the actual leading 16,384 half gaps (primes 3 through 180533). **With the parity tape retained, 5,026 individual raw half-gap heights can remain ambiguous, simultaneously.** A certificate using 589 disjoint blocks with adjacent-pair sums forces the entire depth-16 row; by depth 64 the row is binary. The first 16,384 half-gap apexes are thereby all <=1 from coarser integer data. This is a finite verification, not a uniform-in-prefix bound or proof of Gilbreath.

## Parity is necessary for any local reset
On a finitely supported change in an otherwise fixed tape, one absolute-difference step is (1+shift) modulo 2. A nonzero finite parity change cannot vanish after any finite depth if we retain its full causal cone: multiplication by (1+X)^d in F_2[X,X^-1] is injective. Equivalently, the extreme changed bit has a unique path to the extreme edge of the output support. Thus no locally erased block can permit an odd change of an individual entry. This explains why the all-magnitude adjacent-sum erasure search fails for structural reasons. The modulo-2 register is not an optional heuristic.

## Erasure certificates and composition
Know the individual parity lane and adjacent two-gap sums inside a block I=[a,a+m-1]. All compatible positive gaps take the form x_j=A_j+(-1)^(j-a)t, with even t between explicit positivity endpoints (rounded inward to even integers). If its full d-step causal output agrees for all feasible t, with the surrounding d-site collar fixed, call it a d-erasing block. Importantly this test permits arbitrary changes of comparison signs; it is not a frozen-affine certificate. A verifier may choose any compatible representative, reconstruct the finite candidates from the readings alone and test every candidate against the representative. No individual gap in I is read.

For a common depth D, take blocks of erasure depth d<=D separated by at least D unmodified sites. Any row-D output depends on a length-(D+1) contiguous input interval. Such an interval intersects at most one changed block. Therefore each output is invariant under the product of ALL compatible choices in all blocks, regardless of how many blocks there are. At smaller depths the same spacing keeps each relevant collar fixed. One can use weighted interval scheduling on the padded intervals [a,a+m+D-1] to maximize the sum of any nonnegative block weights (here number of ambiguous gaps or number of blocks, equivalently saved raw integer queries). Greedy replacement of each block by an arbitrary representative hence produces exactly the true row D, even if the original tape is never reconstructed inside the blocks.

## Exact finite leading-prefix experiment
Generate the first 16,384 half gaps starting at prime 3. Search block lengths 2,...,10 and depths <=16, requiring 16 fixed sites on each side. Retain all even-gauge possibilities, not just one perturbation. Find 48,433 nontrivial erasing candidate blocks. At D=16, interval scheduling maximizing ambiguous entries selects 589 blocks totaling 5,026 ambiguous heights. There are 11,358 exact raw gaps outside the blocks and 4,437 exact adjacent sums inside, for 15,795 integer readings plus the given parity lane. The ambiguity product exceeds 2^667 (log2 product ~667.5586). The selected locations are witness metadata, not claimed free in a worst-case adaptive query algorithm; the verifier can check their erasures from the specified coarse readings.

Reconstruct a representative using the low even t for every block. All selected collar checks pass; row 16 (length 16368) equals the actual prime row and has maximum 20. The first 16 input half gaps are unmodified, so every leading apex before depth 16 is exact. The leading entries through depth 64 are all in {0,1}, and row 64 is binary on its whole length. All subsequent rows remain binary. Thus the certificate proves the full leading finite prefix, not merely one local apex. Adding the initial difference 3-2=1 to the usual even prime-gap tail gives the original Gilbreath leading-one property for the corresponding finite prime prefix.

Different objectives: maximizing the number of disjoint blocks at D=13 gives 792 blocks and saves 792 integer readings, with 1,817 individual gaps ambiguous. At D=16 the count optimum is 767 blocks, length objective 589 blocks / 5,026 gaps. These are optima in this restricted padding/block-length/erasure model, not universal information lower bounds.

## Deterministic replay
```js
let N=1000000,sieve=new Uint8Array(N+1).fill(1);sieve[0]=sieve[1]=0;
for(let i=2;i*i<=N;i++)if(sieve[i])for(let j=i*i;j<=N;j+=i)sieve[j]=0;
let primes=[];for(let i=3;i<=N;i+=2)if(sieve[i])primes.push(i);
let g=primes.slice(1).map((p,i)=>(p-primes[i])/2).slice(0,16384);
let S=16,cut=g.length,candidates=[],counts=Array(S+1).fill(0);
const step=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
for(let len=2;len<=10;len++)for(let a=S;a+len+S<=cut;a++){
 let block=g.slice(a,a+len),lo=-Infinity,hi=Infinity;
 for(let j=0;j<len;j++)if(j%2)hi=Math.min(hi,block[j]-1);else lo=Math.max(lo,1-block[j]);
 lo=2*Math.ceil(lo/2);hi=2*Math.floor(hi/2);if(hi<=lo)continue;
 let base=g.slice(a-S,a+len+S),multi=[];
 for(let t=lo;t<=hi;t+=2)if(t!==0){
  let v=base.slice();for(let j=0;j<len;j++)v[S+j]+=(j%2?-t:t);multi.push(v);
 }
 for(let d=1;d<=S;d++){
  base=step(base);multi=multi.map(step);
  if(multi.every(v=>v.every((x,i)=>x===base[i]))){
   counts[d]++;candidates.push({a,len,d,lo,hi});break;
  }
 }
}
console.log(counts,candidates.length); // 48433
function schedule(D,mode){
 let starts=Array.from({length:cut},()=>[]);
 for(let c of candidates)if(c.d<=D)starts[c.a].push(c);
 let dp=new Float64Array(cut+17),take=Array(cut).fill(null);
 for(let i=cut-1;i>=0;i--){
  dp[i]=dp[i+1];
  for(let c of starts[i]){
   let w=mode==="count"?1:c.len;
   let v=w+dp[Math.min(cut,c.a+c.len+D)];
   if(v>dp[i]){dp[i]=v;take[i]=c}
  }
 }
 let selected=[];for(let i=0;i<cut;){let c=take[i];if(c){selected.push(c);i=c.a+c.len+D}else i++}
 return selected;
}
let sel=schedule(16,"gaps"),rep=g.slice();
for(let c of sel)for(let j=0;j<c.len;j++)rep[c.a+j]+=(j%2?-1:1)*c.lo;
let base=g.slice(),firstBinary=null;
for(let d=0;d<=64;d++){
 if(rep[0]>1)throw Error("leading wall");
 if(d===16 && rep.some((v,i)=>v!==base[i]))throw Error("row16");
 if(rep.every(v=>v<=1)&&firstBinary===null)firstBinary=d;
 if(d<64){rep=step(rep);base=step(base)}
}
if(firstBinary!==64)throw Error("reset");
console.log({blocks:sel.length,ambiguous:sel.reduce((q,c)=>q+c.len,0),
  bits:sel.reduce((q,c)=>q+Math.log2((c.hi-c.lo)/2+1),0), firstBinary,
  endpoint:primes[16384],countOpt13:schedule(13,"count").length});
```

## Connections and remaining target
- The complete historical Rule90 replay (a6d94aaf) and the named Pascal path argument: the parity edge survives independent of sign choices, so the even-gauge restriction is logically necessary for a finite full-cone reset.
- The noisy-sketch Griesmer overlapping-puncture cutoff (01e552a8): count raw information only after retaining the physical erasure bank. This certificate protects an entire correlated product of gap alternatives, not one picked alternative.
- The toothpick cap's orphan 63 as three doublings (1012d303): influence cones cannot be counted as independent if they intersect. The padded-interval DP supplies the exact geometry of nonintersecting cones before the erased frontier.
The natural next step is variable-depth scheduling (earlier block erasures may allow closer spacing) and replacing the given parity lane by inexpensive span checks. Without an all-depth theorem controlling such erasures on the infinite consecutive-prime tape, this does not prove Gilbreath.

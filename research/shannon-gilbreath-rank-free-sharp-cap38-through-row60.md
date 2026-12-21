# Rank-free sharp height caps through row 60: cap 38

Extend [Erdős's two-diagonal rank-free certificate](https://github.com/eliottcassidy2000/math/blob/8bacde1217f096bba997cdc4901a5ffb967edb99/research/erdos-gilbreath-rank-free-through-row18-two-diagonals.md) and [row34](https://github.com/eliottcassidy2000/math/blob/45a7157087e0d7ba054f869075618ce65f451893/research/erdos-gilbreath-rank-free-sharp-cap56-rows29-through34.md). On the same million-half-gap panel, all height caps through row 60 are certified by unindexed data only. The sharp caps at rows 35,38,42,48,50,55,58,59,60 are respectively 55,53,50,46,44,42,40,39,38. The full cap list:
```
77,74,73,72,72,71,70,70,70,70,67,66,65,64,64,63,62,61,61,61,60,59,59,58,58,57,57,57,57,56,56,56,56,56,56,55,54,54,53,52,52,51,50,50,50,49,48,47,46,46,44,44,43,43,43,42,42,42,40,39,38
```

The [fixed certificate bank](https://github.com/eliottcassidy2000/math/blob/b07a72bcb8603e3aa4b7ef789f99bc8b15beeca0/research/shannon-gilbreath-rank-free-row60-bank.json) supplies 2,370 marked intervals, 516 global prime divisor screens, and 4,314 extra unindexed primes. Its witness chain has 244,052 jumps, ordinary jumps at most 78, marked jumps at most 154. No named composite endpoint checks remain. The final verifier visits at most 2,370 positioned candidate words in any layer, testing only the 33 strict cap drops. This is a larger but deeper bank, not a smaller certificate at earlier cutoffs.

## Proof logic
The chain bounds all true raw half-gaps by 77, and any one larger than 39 lies wholly within a marked jump (a consecutive-prime gap cannot cross a verified chain prime). A forbidden depth-t value ≥C[t]+1 has a path through successive larger children of size at least that value. Since raw inputs are positive, the terminal raw gap exceeds it by at least one, hence is greater than 39 even at row 60. Starting at such a marked raw pair and growing both ways enumerates the entire high path. At each growth the two exact boundary diagonals suffice to recover every newly created cell, so the old proper-row caps can reject any impossible placement. A proposed edge cannot skip a named prime, nor can its endpoint be a proper multiple of a named screen prime. These checks may leave pseudo-primes, but **all true words survive the tests**. Every tested forbidden layer empties. Unchanged caps follow from monotonicity of the row maximum. Three short actual prime windows in the bank verify sharpness of every listed cap, including rows 49 and 57 where the maximizing start changes.

## Compressing the generator into a fixed certificate

The bank producer used the full prime list only to select witness data. As candidate hot words grow, a composite endpoint emits its proper factor, and a nonconsecutive prime pair emits an interior prime. This first produced 10,573 named divisor checks and 4,484 prime values (including inherited checks). The paired transfer that removes unnecessary information is:

* Replace named composite checks by a set cover of their endpoint factors. All selected factors are global prime screens. Across 10,573 endpoints, a greedy factor cover chose 501 distinct primes, 15 of which were already in the initial wheel through 127. Thus 516 screens total, zero named composite checks.
* Record all 7,965 rejected prime-to-prime intervals and stab them in ascending right-end order with the latest actual interior prime; the chain and inherited witnesses are free. The greedy minimum stab for those recorded intervals needs 4,314 extra prime values including inherited witnesses. This is optimal for the recorded interval subproblem, not claimed optimal for the whole proof bank.

The fixed-bank verifier below uses no raw endpoint primality check on any candidate; primality is called only for the supplied witness primes, screen primes, and sharpness windows, and to generate then verify the chain. The prime sieve used to emit the chain is not consulted in the hypothetical-word search. Rerunning with only the fixed bank reproduced emptiness for all 33 sites; the global screens can be precompiled to a Boolean divisibility table. The producer and the verifier have different purposes.

## Standalone verifier
Save the linked certificate bank as `shannon-gilbreath-rank-free-row60-bank.json` and run the following Node script from that directory.

```js
const F=require("./shannon-gilbreath-rank-free-row60-bank.json");
function verify(F){
const {B,D,N,C,marks,extra,Q}=F,short=2*B;
let bad=new Uint8Array(N+1),p=[];
for(let d=3;d*d<=N;d+=2)if(!bad[d])for(let x=d*d;x<=N;x+=2*d)bad[x]=1;
for(let x=3;x<=N;x+=2)if(!bad[x])p.push(x);
const prime=x=>x>=3&&x<=N&&(x&1)&&!bad[x];
for(let q of Q)if(!prime(q))throw Error("screen");for(let x of extra)if(!prime(x))throw Error("witness");
let blocked=new Uint8Array(N+1);for(let q of Q)for(let x=3*q;x<=N;x+=2*q)blocked[x]=1;
let chain=[3],j=0;for(let [a,b] of [...marks,[N,N]]){if(a<p[j]||!prime(a)||!prime(b)||b<a||b-a>154)throw Error("mark");while(p[j]<a){let k=j+1;while(p[k]<=a&&p[k]-p[j]<=short)k++;if(--k===j||!prime(p[k])||p[k]-p[j]>short)throw Error("chain");chain.push(p[k]);j=k}if(a!==b){while(p[j]<b)j++;if(p[j]!==b)throw Error("anchor");chain.push(b)}}
if(chain.length-1!==F.chain)throw Error("chain count");
const known=new Set([...chain,...extra]),floor=new Int32Array(N+1);
for(let x=0,j=0;x<=N;x++){if(known.has(x))j=x;floor[x]=j}const past=(a,b)=>floor[b-1]>a,unit=x=>!blocked[x];
let peaks=[];for(let t=1;t<=D;t++){if(C[t]===C[t-1])continue;if(C[t]+1<B||C[t]>C[t-1])throw Error("cap");let want=C[t]+1,S=new Map();
const insert=(A,x,L,R)=>A.set(x.join(),{x,L,R});
function grow(A,{x,L,R},y,left){let old=left?L:R,other=left?R:L,h=left?(x[0]-y)/2:(y-x.at(-1))/2,side=[h];for(let n=1;n<=old.length;n++){let a=Math.abs(side[n-1]-old[n-1]);if(n<t&&a>C[n])return;side.push(a)}let apex=side.at(-1);if(apex<want)return;if(left)insert(A,[y,...x],side,[...other,apex]);else insert(A,[...x,y],[...other,apex],side)}
for(let [a,b] of marks)for(let u=a;u+2*(B+1)<=b;u+=2)if(unit(u))for(let v=u+2*(B+1);v<=b;v+=2)if(unit(v)&&!past(u,v)){let h=(v-u)/2;if(h>=want&&h<=77)insert(S,[u,v],[h],[h])}
let peak=S.size;for(let len=1;len<=t;len++){let A=new Map;for(let s of S.values()){let l=s.x[0],r=s.x.at(-1);for(let y=l-2;y>=Math.max(3,l-154);y-=2){if(past(y,l))break;if(unit(y))grow(A,s,y,true)}for(let y=r+2;y<=Math.min(N,r+154);y+=2){if(past(r,y))break;if(unit(y))grow(A,s,y,false)}}S=A;peak=Math.max(peak,S.size)}
if(S.size)throw Error("survivor "+t);peaks.push([t,peak])}
let best=Array(D+1).fill(0);for(let w of F.sharp){for(let i=0;i<w.length;i++){if(!prime(w[i]))throw Error("sharp prime");if(i)for(let x=w[i-1]+2;x<w[i];x+=2)if(prime(x))throw Error("sharp adjacency")}
let a=w.slice(1).map((v,i)=>(v-w[i])/2);for(let t=0;a.length;t++){best[t]=Math.max(best[t],a[0]);a=a.slice(1).map((v,i)=>Math.abs(v-a[i]))}}
if(best.some((v,i)=>v!==C[i]))throw Error("not sharp");
return {chain:F.chain,screens:Q.length,extra:extra.length,marks:marks.length,peaks}
}
console.log(verify(F));
```

The independently rerun fixed verifier returned chain 244052, screens 516, extra 4314, marks 2370, peaks 5,7,8,9,11,25,30,40,42,46,65,72,79,102,112,128,164,186,216,271,300,338,406,484,541,670,751,1137,1266,1395,2062,2370,2370 in strict-drop order. No indexed prime ranks, mod4 tape, or measured candidate heights are used as input. A sharp cap 38 is not the binary wall, and finite height certificates do not imply the infinite conjecture.

## Archive transfers
* [Exact cap witness graph](https://github.com/eliottcassidy2000/math/blob/9d1a762b63edaaa0b80b90c25b6e416a53356ceb/research/shannon-gilbreath-wheel-robust-cap-witness-and-rank-tolerance.md): the interval-stabbing half is a primal/double constraint on sparse prime witnesses, applied only after high-cone pruning.
* [Factor divisor Ferrers board](https://github.com/eliottcassidy2000/math/blob/main/research/shannon-gilbreath-carry-tensor-full-generalized-support-hierarchy.md): global screened factors cover entire endpoint fibers; exact endpoint information survives only where needed, like the tensor support hierarchy.
* [Recamán inverse-pair symmetry register](https://github.com/eliottcassidy2000/math/blob/main/research/euclid-recaman-normalizer-one-pair-cube-seam.md): generation and verification are different budgets; here the bank is generated from all primes but verified without giving their rank order to the candidate search.

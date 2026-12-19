# Five-block fences reverse their ranking at large cutoffs

Compare two named configurations from the [five-block Pareto census](https://github.com/eliottcassidy2000/math/blob/dd5c58612c6732bd73ca0c73dc00cbbf83e037e6/research/erdos-gilbreath-mixed-five-fence-pareto-census.md). The shortest start spread needs guard cap 193; the shortest placement with cap 163 is longer. **At sufficiently large common guard caps, the cap-193 pattern has strictly *more* fully guarded phases as a fraction of its own mark-safe phases.** The ranking differs from feasibility at the smallest possible cutoff.

Let A be the distinct marked offsets and H the internal holes. On the uniform mark-safe phases modulo the primorial for a common cutoff B, let r_p(Z)=|Z mod p| and S(Z)=product_p (1-r_p(Z)/p)(1-1/p)^(-|Z|). By CRT, for a specified subset J of holes,
```
Pr(every hole in J remains unguarded)
 = product_(p<=B) (p-r_p(A union J))/(p-r_p(A)).
```
This is a finite wheel identity, not a prime independence assumption. For fixed A,H, the product is either eventually zero or asymptotic to S(A union J)/S(A) times (exp(-gamma)/log B)^|J|, by [Mertens's product theorem](https://math.colgate.edu/~integers/graham17/graham17.pdf) and absolute convergence of each singular series for large p. Therefore by the two Bonferroni bounds the probability some internal hole is unguarded equals
```
(exp(-gamma) / log B) (sum_(h in H) S(A union {h}) / S(A) + o(1)).
```
This integrates the [fixed low-wheel completion law](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-wheel-completion-poisson-law-and-span116-first-guard.md) over *all* low phases, even though their residual holes have different names and different survival constants.

The normalized sums of singular-series ratios are rigorously in (118,120) for the nearest placement and (132,135) for the cap-163 placement. Before the tail, at B=100000 their values are in (118.7658,118.7660) and (133.4599,133.4602). For each hole and p>B a collision with a mark can happen for at most 2|A| primes in total: each nonzero difference is smaller than B^3. Each collision contributes log(p/(p-1))≤1/(B-1). Without a collision the normalized local factor is 1-|A|/((p-1)(p-|A|)); this is a lower bound even when two marks collide, since the true modulus count is at most |A|. Summing its negative log over integers p>B gives at worst -2|A|/(B-|A|). Thus the common multiplicative tail factors lie between exp(-2|A|/(B-|A|)) and exp(2|A|/(B-1)). The intervals are disjoint by a wide margin.

## Exact fixed-point replay of the truncated sums
```js
const X=[[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,82,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292],[0,8,18,24,30,38,44,50,60,68,72,78,84,92,102,108,110,114,122,128,134,138,140,144,152,162,170,180,182,192,194,198,204,212,222,224,234,242,248,254,260,270,278,282,284,290,294],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,214,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,10,12,16,22,30,36,40,42,52,54,64,72,82,84,94,96,106,114,124,126,136,144,154,162,172,180,186,192,196,204,210,220,226,232,240,246,250,252,256,262,264,274,276,280,282,292],[0,4,10,12,16,24,34,40,46,52,60,70,72,82,90,96,100,102,112,114,124,132,142,150,154,156,160,166,172,180,184,186,192,202,210,216,222,226,234,244,250,256,264,270,276,286,294]];
const cfg=[[[1,5,2,3,2],[0,248064704256,3912766840108,4668144730746,4960857143368]],[[0,5,0,2,2],[0,2346030053736,2626695451380,4018959046228,5793662827078]]];
const B=100000,W=10n**22n,S=new Uint8Array(B+1).fill(1),pr=[];
for(let p=2;p<=B;p++)if(S[p]){pr.push(p);for(let j=p*p;j<=B;j+=p)S[j]=0}
for(const [ts,d] of cfg){
 const A=ts.flatMap((t,i)=>X[t].map(x=>d[i]+x));
 const H=ts.flatMap((t,i)=>Array.from({length:X[t].at(-1)-1},(_,k)=>k+1).filter(x=>!X[t].includes(x)).map(x=>d[i]+x));
 let z=H.map(h=>[h,W,W]);
 for(const p of pr){
  const C=new Set(A.map(a=>a%p)),m=C.size;if(m===p)throw Error("inadmissible");
  for(const x of z){const hit=C.has(x[0]%p);const a=BigInt(hit?p:p*(p-m-1)),b=BigInt(hit?p-1:(p-1)*(p-m));x[1]=x[1]*a/b;x[2]=(x[2]*a+b-1n)/b;}
  if(p<300)z=z.filter(x=>x[2]!==0n);
 }
 console.log(z.length,z.reduce((s,x)=>s+x[1],0n),z.reduce((s,x)=>s+x[2],0n));
}
```
The units are 10^-22. The two interval endpoints are 1187658967994789035897039 and 1187658967994789036079006 and 1334600326401109592900275 and 1334600326401109593111070. This ranks conditional CRT phase proportions, never actual simultaneous prime occurrences.

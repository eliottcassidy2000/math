# Two inverse-totient observers first fail at different levels

Write phi(n) for Euler's totient, sigma(n) for the sum of divisors, and s(n)=sigma(n)−n for the aliquot sum. Comparing the first 42 output levels suggests an exact finite question relevant to both archives: how long does a second named arithmetic read separate the inputs of a totient fiber?

- The map n -> (phi(n),s(n)) is injective on phi(n)<=47. At the first failing level, **48**, its only collision is **180 and 210**, both with aliquot sum **366**.
- The map n -> (phi(n),sigma(n)) is injective on phi(n)<=79. At the first failing level, **80**, its only collision is **220 and 246**, both with divisor sum **504**.

This distinction is not visible from the cardinalities of the totient fibers. The extra read is the *proper* versus *all* divisor sum. For a fixed first output, replacing a second read s by sigma=s+n can break an existing collision, and can create a different collision at a later level. Neither claim establishes a full classification or proves Carmichael's totient conjecture.

## Completeness proof

For every prime power p^a, phi(p^a)^2/p^a=p^(a−2)(p−1)^2>=1 except at p^a=2, where it is 1/2. Multiplying over coprime factors gives n<=2 phi(n)^2. Thus checking levels through 80 requires only n<=12,800. The sieve below has no height heuristic. It also regenerates all 85 preimages of the output interval 1–42; the largest input there is 150.

```js
const N=2*80**2,phi=Int32Array.from({length:N+1},(_,i)=>i),sigma=new Int32Array(N+1);
for(let p=2;p<=N;p++)if(phi[p]===p)for(let n=p;n<=N;n+=p)phi[n]-=phi[n]/p;
for(let d=1;d<=N;d++)for(let n=d;n<=N;n+=d)sigma[n]+=d;
function first(proper){
 const seen=new Map();let level=Infinity,w=[];
 for(let n=1;n<=N;n++){
  if(phi[n]>80)continue;
  const v=sigma[n]-(proper?n:0),k=phi[n]+":"+v;
  if(seen.has(k)){if(phi[n]<level){level=phi[n];w=[];}if(phi[n]===level)w.push([seen.get(k),n,v]);}
  else seen.set(k,n);
 }
 return [level,w];
}
const pre=Array.from({length:N},(_,i)=>i+1).filter(n=>phi[n]<=42);
if(pre.length!==85||pre.at(-1)!==150||
 JSON.stringify(first(true))!=="[48,[[180,210,366]]]"||
 JSON.stringify(first(false))!=="[80,[[220,246,504]]]")throw Error("ledger");
```

A literal proof lane: at fixed totient, if prime factors are assigned then both sigma and phi factor multiplicatively, whereas subtracting n couples the factors. The examples let a search tell whether its proposed comparison is actually preserving the intended observable. It is still open here to classify collisions by shared prime support or construct infinite collision families with both second reads controlled.

# The flat-row-84 phase has an exact adaptive budget for every lie count

[Lagrange's two-lie calculation](https://github.com/eliottcassidy2000/math/commit/54a73d40d9528f38e5646facb8166a125a063437) gives 194 adaptive reads and 320 fixed reads for the binary 128-slot order-85 phase. The same two numbers are the first cases of an exact law, with no large-lie asymptotics:

    adaptive = 64(e+1)+e+f,
    fixed    = 64(2e+f+1),

for e≥1 adversarial wrong replies and f≥0 flagged erasures. Repeated coordinate reads count individually and the entire valid phase must be recovered. With no lies the adaptive budget is 85+f (repeat erased reads of a determining 85-coordinate set); the fixed expression above is also valid for e=0 and f≥1. No error or erasure is assumed to follow a statistical law.

## Why every first transcript leaves at most two candidates

Write the phase as (A,B), with 64-slot halves, so A+B lies in C(21,64). Its only possible raw weight-two differences are the 64 full opposite-pair flips, and its other nonzero differences have even weight at least four. The quotient C(21,64) has minimum weight four, whose supports are the sixteen disjoint quartets {i,i+16,i+32,i+48}; these are Lagrange's quotient calculation, also replayed by the syndrome below. Quotient parity ensures raw parity.

For the first bank, read each A-slot ceil((e+1)/2) times and each B-slot floor((e+1)/2) times. This costs 64(e+1). Any two candidates within e lies differ on at most 2e reported coordinates, counting multiplicity.

* If e is odd, any raw weight-four or larger difference already costs at least 2e+2. Thus two distinct viable candidates differ by exactly one opposite-pair flip.
* If e=2k is even, the only additional possible difference is a raw weight-four word supported wholly in the lightly read B-half, hence one of the sixteen disjoint quotient quartets. Opposite-pair flips cost 2k+1 and those B-quartets cost 4k.

In either case a viable list of three is impossible. From a fixed candidate, two different opposite-pair flips have mutual distance 2(e+1)>2e. Two B-quartet flips are disjoint and cost 8k. In the mixed case, a pair flip and a B-quartet flip overlap in at most the B-coordinate of that pair. Their difference then costs at least 4k+1. Thus the graph of possible close differences has no triangle. This replaces the need for a separate syndrome case analysis at each e.

If candidates remain two, let their remaining lie allowances be r₁,r₂. Since their mutual reported distance is at least e+1, we have r₁+r₂≤e−1. Read a coordinate on which they differ r₁+r₂+1 times; the two possible answer sets are disjoint. This costs at most e more. This is the two-candidate coordinate version of the transcript budget in [Spencer and coauthors' channel liar game](https://cs.nyu.edu/~spencer/papers/k_channelsubm.pdf); arbitrary subset questions are not used here.

## Lower bound on a truthful branch

Every truthful transcript must read every opposite pair at least e+1 times. Otherwise flipping that pair could reproduce the transcript with at most e lies. Stop the truthful path at the first moment when every pair has reached that threshold, requiring at least 64(e+1) reads. Invert the reply just given. The original phase now has one lie spent, while its flip on that last pair has exactly e lies spent (on that pair's previous e reads).

With at most e−1 queries still available the latter can answer truthfully, and the former can imitate it using at most e−1 further lies. Therefore at least e additional reads are necessary. This applies to unrestricted adaptive choice of queried coordinates, not only to the displayed first bank.

For flagged erasures, immediately repeat a flagged query in the upper protocol. In the lower bound an adversary can erase the first f queries, leaving no information before the lie-only game; thus exactly f adds to the adaptive result. For fixed schedules the minimum required reported distance is d=2e+f+1, hence at least d reads on each opposite pair. Use floor(d/2) reads of one half and ceil(d/2) of the other; non-pair differences cost at least 4 floor(d/2)≥d for d≥2. The rank-85 noiseless lower bound follows because at most one bit is learned per read, and a determining 85-coordinate set exists. These arguments are for flagged erasures and adversarial incorrect values, not the biased or uniform null tests.

## Archive, next test, and replay

The [complementary Jordan corner session](https://github.com/eliottcassidy2000/math/commit/6c558024373d8d6f2455d7509e0642973f58547c) splits a large binomial operator into two smaller pieces while preserving only the information needed for the particular profile. Here two-half weighting leaves a pair flip and a small quotient spectrum as the only relevant difference types. For another dyadic order the same proof would apply if its possible minimum-weight quotient supports still gave a triangle-free close-difference graph. This is a phase-read budget, not another exclusion of physically realizable primes.

Replay extracts all 16 low-weight quotient supports from 2,016 syndrome-pair controls, then checks the triangle-free property in 62,112 weighted difference comparisons through e=24. The proof for all e is the weight and capacity argument above.

```js
const H=64,bit=j=>1n<<BigInt(j);
let modulus=1n;for(let i=0;i<43;i++)modulus^=modulus<<1n;
const syndrome=Array.from({length:H},(_,i)=>{
 let x=bit(i);for(let j=i;j>=43;j--)if(x&bit(j))x^=modulus<<BigInt(j-43);return x;
});
const reversed=new Map();
for(let i=0;i<H;i++)for(let j=i+1;j<H;j++){
 const z=syndrome[i]^syndrome[j],v=bit(i)|bit(j);
 if(!reversed.has(z))reversed.set(z,[]);
 reversed.get(z).push(v);
}
const W=new Set();
for(const group of reversed.values())for(let i=0;i<group.length;i++)for(let j=0;j<i;j++)W.add(group[i]^group[j]);
const wish=new Set(Array.from({length:16},(_,i)=>[i,i+16,i+32,i+48].reduce((z,x)=>z|bit(x),0n)));
if(new Set(syndrome).size!==64||syndrome.includes(0n)||W.size!==16||[...W].some(x=>!wish.has(x)))throw Error("quotient spectrum");
const P=Array.from({length:H},(_,i)=>bit(i)|bit(i+H));
let weightedPairs=0;
for(let t=1;t<=24;t++){
 const D=t%2?P:P.concat([...W].map(x=>x<<64n)),a=Math.ceil((t+1)/2),b=Math.floor((t+1)/2);
 function dist(x){
  let w=0;for(let z=x;z;z&=z-1n)w+=(z&-z)<bit(64)?a:b;return w
 }
 for(let i=0;i<D.length;i++){
  if(dist(D[i])>2*t)throw Error("missing neighbor");
  for(let j=0;j<i;j++){if(dist(D[i]^D[j])<=2*t)throw Error("triangle");weightedPairs++;}
 }
}
console.log({syndromes:syndrome.length,pairControls:2016,quartets:W.size,weightedPairs});
```

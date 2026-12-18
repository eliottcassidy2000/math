# A certified local-density gain for the depth-118 launch

The [depth-118 launch address](./gilbreath-fourteen-flip-depth-118-launch-translation.md) extends the [depth-117 witness](./gilbreath-depth-117-sharp-fourteen-row-one-flips.md) by precisely one new offset after translation. Both offset sets are admissible. Let S(A)=∏_p (1−ν_A(p)/p)(1−1/p)^(−|A|) be the Hardy–Littlewood singular series, where ν_A(p) counts the represented residues. For those exact two sets,

    7.704 < S(A_118)/S(A_117) < 7.714.

This is a local density ratio, not an unconditional prime-counting theorem. Under the two Hardy–Littlewood prime-tuple asymptotics, among translations of the depth-117 tape with all its named labels prime, the fraction with the launched label also prime is asymptotic to this ratio divided by log X. Consecutiveness is not imposed here.

## A tail bound that only pays for the new mark

For any finite admissible A of n distinct marks and one new mark b with A∪{b} admissible, put D=max_(a∈A)|b−a|. At a prime p write ν=ν_A(p). If the new mark hits an already occupied residue then the local ratio is p/(p−1); otherwise it is

    1 − ν / ((p−1)(p−ν)).

For p>Y>n+1, the logarithm in the latter case is at least −ν/[p(p−ν−1)], using log(1−x) ≥ −x/(1−x). This also lower-bounds the positive collision case. Summing over integers greater than Y, the log tail is bounded below by

    − n / (Y (1−(n+1)/(Y+1))).

For an upper bound only collisions matter. A collision costs at most 1/(p−1), and each such prime divides the marked product ∏_(a∈A)(b−a). Hence the sum of log p over collision primes above Y is at most n log D. The log tail above Y is at most

    n log D / (Y log(Y+1)).

This uses the *one marked row* of differences, not the entire pair-difference product of the old tape. Normalizing by the old singular series exactly cancels the old pair ledger.

For the launch, take Y=10^6, n=118 and D<2^125. The lower log error has magnitude below 119/10^6 and the upper log error is below 1135/10^6, using log 2<1 and log(10^6+1)>13 (for example e<11/4). Exponentiating, the tail is at least 1−119/10^6 and at most 1/(1−1135/10^6). These rational inequalities already give the reported interval from the partial product.

## Exact finite product certificate

Use vals from the original inverse recurrence. The exact partial ratio is within (7.70515,7.70517). At each prime, enclose the individual factors by fixed-point integer rounding on both sides; all inequalities at the end are integer comparisons. Translation of either mark set does not affect the residue counts.

```js
const W="10000010000111101010010100110101011011010110110110101011010001001110011010110010000010011010101001101110110010000010";
const F=[108,107,89,88,68,67,51,49,48,47,44,43,41,2], Y=1000000, B=10n**140n;
const old=vals(117,W,F).map(x=>x);
const a=vals(118,"0"+W,F);
const newInOldFrame=a.map(x=>x+2n*((1n<<117n)+1n));
const delta=newInOldFrame.filter(x=>!new Set(old).has(x));
if(delta.length!==1||old.some(x=>!new Set(newInOldFrame).has(x)))throw Error("nesting");
if(old.some(x=>{const h=delta[0]-x;return (h<0n?-h:h)>=(1n<<125n);}))throw Error("height");
const sieve=new Uint8Array(Y+1), ps=[];
for(let p=2;p<=Y;p++)if(!sieve[p]){ps.push(p);for(let j=p*p;j<=Y;j+=p)sieve[j]=1;}
function enclosure(L) {
 const N=BigInt(L.length); let lo=B,hi=B;
 for(const p of ps){
  const P=BigInt(p), v=new Set(L.map(x=>Number((x%P+P)%P))).size;
  const num=BigInt(p-v)*P**(N-1n),den=(P-1n)**N;
  lo=lo*num/den;hi=(hi*num+den-1n)/den;
 }
 return [lo,hi];
}
const [l0,u0]=enclosure(old),[l1,u1]=enclosure(newInOldFrame);
if(100000n*l1<=770515n*u0||100000n*u1>=770517n*l0)throw Error("partial ratio");
if(770515n*(1000000n-119n)*1000n<=7704n*100000n*1000000n)throw Error("lower bound");
if(770517n*1000000n*1000n>=7714n*100000n*(1000000n-1135n))throw Error("upper bound");
```

The gain is compatible with a vanishing conditional fraction of successful launches: the gain multiplies 1/log X, not 1. What is certified is the local correction. The global prime distribution is still a separate input.

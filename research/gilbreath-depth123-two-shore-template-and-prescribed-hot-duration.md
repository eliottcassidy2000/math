# A smaller odd-horizon tape and prescribed long hot runs

The [constant-gap Dickson template](https://github.com/eliottcassidy2000/abstract-structures/blob/eabe6a62877011180d4412bf191f005c9d0bd0bc/abstract-concepts/gilbreath-depth123-actual-extension-and-conditional-nonreturn.md) shows why finite-wheel admissibility cannot force the depth-123 return. [Actual consecutive-prime exceptions](https://github.com/eliottcassidy2000/math/blob/26758ffdfe40ed022ad65a95fa736b547aeeb062/research/gilbreath-depth122-one-billion-recovery-exceptions-and-high-branch.md) now show it fails unconditionally in moving windows. The following improves the construction and gives a different result: arbitrarily long hot runs at a *prescribed* starting horizon, conditionally on the same prime-tuple conjecture.

## A two-shore admissible tape at 123

Write D for the absolute forward difference. Start with k odd ordinary gaps alternating a,P−a and ending with a, then append a,P−a again. For b=(P−2a)/2>1, the half-gap tape has constant first differences b on the prefix. After the first append a, its second-difference row has one last b. After the second append P−a the second-difference row has b at both final sites. Their coefficients in the last apex, computed by XOR after division by b, are k−1 and 1. Since k is odd, the apices are (0,b,b).

At k=123 the prime offsets are two shores jP,jP+a, j=0,…,61, followed by 61P+2a and 62P+a. An even period P must be divisible by every prime at most 62, since a single shore has 62 consecutive multiples of P. The smallest candidate period therefore is the primorial through 61. It works with a=58,320. The span is 7,271,879,644,283,232,201,021,060, more than 10^20 times smaller than the constant-gap example's span. This is the minimal possible *period for this alternating family*; it is not a general span lower bound.

For small primes dividing P, the occupied classes are in {0,a,2a}; the factor 6 in a handles 2 and 3. Test the remaining primes up to 126 directly. A prime above 126 cannot be covered by 126 locations. All conditions and all three integer apices are verified below. The CRT guard argument of the constant-gap template then gives consecutive-prime realizations under Dickson; the span describes the offsets, not a bound on the first prime.

## Prescribing the hot duration exactly

For a tape of ordinary gaps chosen from A and A+2b, write its binary choice at index i as x_i. After the first difference the new row is b times the XOR difference of x. For every n≥1, the apex at prefix length n+1 equals b·s_n, where s_n=Σ_(j⊆n)x_j mod 2 and j⊆n denotes binary submask. This transform is its own inverse: for a fixed submask i⊆n the number of intermediates j is 2^(popcount(n)−popcount(i)), which is odd exactly when i=n.

Thus for any prescribed horizon k≥3 and any L≥1, set s_0=0, s_1=1, set s_n=0 for 2≤n<k, and set s_n=1 for k≤n<k+L. If desired set s_(k+L)=0. Invert the transform to choose the binary gaps. This gives a cool prefix of length k followed by exactly L hot apices and an optional immediate return at the specified next index. One may even set s_n=1 for *all* n≥k: for n>0 the resulting x_n equals the parity of the exceptional submasks j<k with s_j=0, because the sum over all submasks of n vanishes mod 2. Hence the infinite synthetic tail is periodic, of period dividing 2^ceil(log₂ k) (apart from the initial bit at index zero). It is the *same* unscaled tape prefix for all durations.

For each finite duration pick A=P and 2b=P with P the product of primes up to the number of desired sites, so all offsets are multiples of P; larger primes cannot be covered. This makes the finite tape admissible and b>1. Use individual guard primes to forbid every unwanted interior offset. Under Dickson, infinitely many translates are consecutive-prime blocks with this exact cooling duration at the prescribed moving-window horizon. This does not prove arbitrarily long hot runs unconditionally, and does not concern the wall anchored at prime 2.

```js
const ps=[];for(let p=2;p<=126;p++)if(ps.every(q=>p%q))ps.push(p);
const P=ps.filter(p=>p<=62).reduce((a,p)=>a*BigInt(p),1n), a=58320n;
const B=Array.from({length:62},(_,i)=>BigInt(i)).flatMap(j=>[j*P,j*P+a]);
B.push(61n*P+2n*a,62n*P+a);
if(B.length!==126||ps.some(p=>new Set(B.map(x=>x%BigInt(p))).size===p))throw Error("inadmissible");
function apex(r){while(r.length>1)r=r.slice(1).map((x,i)=>x>=r[i]?x-r[i]:r[i]-x);return r[0];}
const G=B.slice(1).map((x,i)=>(x-B[i])/2n), b=(P-2n*a)/2n;
if([123,124,125].map(n=>apex(G.slice(0,n))).join()!==[0n,b,b].join())throw Error("apices");
```

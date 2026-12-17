# A single exact apex ratio stops at eight bits

The [three- and four-report modulus thresholds for four bits](https://github.com/eliottcassidy2000/abstract-structures/blob/25beee2bd7192c4f4ef7923f9ebe991102349871/research/gilbreath-four-mask-modulus-first-three-four-read-threshold.md) raise a scaling question: does a sufficiently large modulus always let one prepared ratio separate the entire mask? In the same dyadic ratio family the answer is **no**. Eight bits still work (least modulus 1033); sixteen or more bits cannot be read by one ratio even with exact integer output. More generally an exact ratio has only exp(O(M/log M)) possible outputs on M bits, so unrestricted recovery needs Ω(log M) reports even adaptively.

## Exact obstruction and the eight-bit modulus

Use P=4M a power of two, n=2P−s, and candidates indexed j=0,…,M−1. Each unguarded ratio factor is max(1,s+1−4j). To encode all M bits using one report no factor may be clipped to one or guarded out. This restricts s to P−3, P−2 or P−1. Listed in increasing order, the three factor banks are:
```
2,6,10,…,4M−2;      3,7,11,…,4M−1;      4,8,12,…,4M.
```
They have exact equal-cardinality subset-product collisions, respectively from
```
1·15=3·5            3·35=7·15            1·6=2·3
```
where the first and third identities are scaled by 2 and 4 per factor. The first collision is available once M≥8, the second once M≥9, and the third once M≥6. Thus at M=16 and every larger allowed power of two, *all three* addresses fail regardless of modulus; guards cannot help because they lose a coordinate outright. In particular three reports cannot correct one adversarial wrong report at any modulus for these mask sizes, since distance three with length three requires every individual report to be injective.

For M=8 the middle bank is 3,7,11,15,19,23,27,31. The factors 7,11,15,19,23,31 have separate prime labels (use 5 for 15). What remains is 3 and 27, whose prime-3 exponents 1 and 3 have distinct binary subset sums. Hence the exact ratio is injective. Modulo 1033 it is still injective, and this is the least modulus; the smallest possible modulus is at least 256 by alphabet size, and all 777 candidates in [256,1032] fail. The exact finite replay is:
```js
function image(q){
 let R=[1];
 for(let j=0;j<8;j++)R=R.concat(R.map(v=>v*(4*j+3)%q));
 return new Set(R).size;
}
for(let q=256;q<1033;q++)if(image(q)===256)throw Error('smaller modulus');
if(image(1033)!==256)throw Error('1033 fails');
```
The two other unguarded families already collide as integers. Three separate repeats of the 1033 report correct one error by majority. This is a modulus statement, not a message-delivery assumption.

## Why increasing the modulus cannot make a report carry M bits

Every exact report is a divisor of the product of its distinct active factors, all integers at most 4M. Consequently its number of possible outputs is at most τ((4M)!), where τ counts positive divisors. For N=4M, the factorial exponent at p is at most N/(p−1), so
```
log τ(N!) ≤ Σ_(p≤N) log(1+N/(p−1)) = O(N/log N).
```
For the last estimate, p≤sqrt(N) contributes O(sqrt(N) log N). For larger primes group p into (N/2^(j+1),N/2^j], use the ordinary Chebyshev upper bound π(y)=O(y/log y), and sum O(N 2^(−j)(j+1)/log N). Any decision tree of exact guarded ratio queries (even choosing the next address and guard from previous answers) has branching at most exp(CM/log M) at each step. To have at least 2^M leaves requires Ω(log M) rounds in the worst case. Reducing modulo any modulus can only decrease a row’s alphabet.

The per-row order is sharp. In the 4×integer bank at s=P−1, keep only factors 4p with p prime in (M/2,M]. Their distinct odd prime valuations identify every subset, so the image has at least 2^(π(M)−π(M/2))=exp(Ω(M/log M)) exact values by the prime number theorem. This does not yet give a matching multi-row upper bound for unrestricted masks: most coordinates need different ways to avoid collisions.

The [complement guard](https://github.com/eliottcassidy2000/math/blob/3b2121a5bbecbd665707f8bbe360f22fdae0f1d9/research/gilbreath-conditioned-apex-ratios-one-bit-prime-mask.md) provides named subsets; the [mod-five four-bit bank](https://github.com/eliottcassidy2000/math/blob/67aaec3582be59c936d85a46ae16cd153feab92d/research/gilbreath-mod-five-four-mask-bits-exact-five-error-correcting-reads.md) shows why a small positive result need not extend by alphabet size alone; the [Petersen repeated-bank census](https://github.com/eliottcassidy2000/math/blob/c38a258a31dcd0e19b212d7064186b6e5f932eea/research/petersen-optimal-closed-bank-rigidity-and-stable-multiplicities.md) supplies the separate example of counting admissible observations rather than ambient labels. This is an abstract resource bound for palette ratios, not a primality-testing complexity claim or a limit on future Fermat primes.

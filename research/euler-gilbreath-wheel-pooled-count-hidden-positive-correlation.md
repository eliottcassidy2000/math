# The same CRT count law can hide opposite named dependence

Fix a protected site at 0 and track designated holes at offsets 2,4,8,16. Condition the start residue at each odd prime on not hitting the protected site. The safe mod-3 phase leaves precisely one of the pairs {2,8} and {4,16}, each with probability 1/2. At any larger prime the members of either pair are distinct and nonzero: differences are 6 and 12, and the offsets are powers of two. Consequently the two conditional remaining-count laws are identical at every cutoff. Pooling leaves that count law unchanged, so it remains Poisson-binomial by the [fixed-phase theorem](https://github.com/eliottcassidy2000/math/blob/43db7316d7d202833763c30b38952567c2b43100/research/euler-gilbreath-wheel-real-rooted-bernoulli.md).

But the named holes 2 and 8 are positively correlated after pooling. Let s=product(1−b_p), t=product(1−2b_p), b_p=1/(p−1), over the primes after 3 through the cutoff. The conditional pair law has strictly negative covariance t−s² if a prime after 3 is included. The pooled covariance is t/2−s²/4, positive because

    t/s² = product(1−1/(p−2)²) > product_(m>=3)(1−1/m²) = 2/3 > 1/2.

At cutoff 11 their two marginals are 135/480 and the joint is 64/480. In the companion template with only the two designated holes 2 and 8, the pooled count masses are (274,142,64)/480. Its generating polynomial has negative discriminant, so it cannot be Poisson-binomial. The distinction is not a contradiction to fixed-phase real-rootedness: it is caused by forgetting which pair survived the initial phase.

```js
let a=[0,0,0],b=[0,0,0],m=0,j=0;
const P=[3,5,7,11];
for(let n=0;n<1155;n++)if(P.every(p=>n%p)){
 const open=h=>P.every(p=>(n+h)%p);
 a[[2,4,8,16].filter(open).length]++;
 b[[2,8].filter(open).length]++;
 m+=+open(2);j+=+(open(2)&&open(8));
}
if(String(a)!=="68,284,128"||String(b)!=="274,142,64"||m!==135||j!==64)throw Error("counts");
```

These are designated-site CRT phase counterexamples, not actual consecutive-prime windows.

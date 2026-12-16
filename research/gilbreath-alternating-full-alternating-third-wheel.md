# A third Pascal block keeps the first hit but raises the prime-wheel cost

Write b=2k for a dyadic width b≥8. Use A=(C+K,C) repeated k times and F=b copies of C+5K. The [two-block mixed seam](https://github.com/eliottcassidy2000/math/blob/20881af7cd8963630150a9b01d18cf24f0ce8e5d/research/gilbreath-mixed-pascal-mask-common-first-hit-admissible.md) extends to AFA with no change to its first hit: the left values through depth b are C+K, K, then zeros, then 4K. No third-block cell enters those cones. The mod-3 start also survives, because both kinds of blocks return to the same ternary residue. Other prime wheels need not survive.

**Exact fixed-ratio rule.** For C=K=S, the minimal admissible S is the product of:
- all primes p≤3k+1 except 3;
- the primes 3k+1<p≤3k+5 with p≡2 mod 3, provided k≥8.

At b=8 this is 10010, compared with 770 for the two-block family. Allowing C/K to vary, the sharp maximum-gap minimum at width eight is **2730** (unique C=980, K=350), compared with **210** for the two-block optimum. This is prime-tuple admissibility, not a consecutive-prime construction.

## Why there is a four-integer fringe

For a prime p≥5 and unit scale, center at the first seam and divide by 3. If r=2/3 mod p in [0,p−1], the visited residues are the union of
```
[-k,0], [r-k,r-1], {0,2,...,4k}, [4k,5k], [4k+r,5k+r-1]
```
reduced mod p. This is a constant-size interval description even as the blocks grow. The first and last pairs encode the incoming and outgoing alternating blocks. More generally one translates these local types by the scaled prefix sum of the preceding blocks, so the same description works for any A/F word. Parity fills for unit scale and the ternary wheel does not. An odd prime p≤2k+1 fills from F alone.

For 2k+1 < p ≤ 4k+1, after the evens and the two unshifted intervals, the missing residues are precisely the odd integers from L=5k−p+2 to U=p−k−2. In particular the board is filled when p≤3k+1. Suppose p>3k+1:

- If p≡1 mod 3, r=(p+2)/3. The left shifted interval ends below U. The right shifted interval starts at 4k−p+r after reduction, and its end 5k−p+r−1 is also below U. Thus U survives.
- If p≡2 mod 3, r=(2p+2)/3. The left interval covers all remaining odds exactly when 5p≤18k+4 (start≤L) and p≤3k+5 (end≥U). If the first fails, L is also below the right shifted start since the start exceeds L by r−k−2. If just the second fails, the right shifted start is above U: the difference is (15k−4p+8)/3>0 under 5p≤18k+4. Any wrapped low piece of the right interval ends below L, by the difference p−r+3. For k≥8 the first inequality is automatic in the claimed fringe. At k=4, the only fringe prime of the right type is 17, which fails the first inequality.

For p>4k+1 look only at the 2k odd residues in [1,4k−1]. The unshifted intervals contribute at most max(0,5k−p)+1 total: each intersects this test interval in a run of at most max(0,5k−p)+1 integers. The shifted intervals contribute at most k+1: the left never wraps and each has even length k, while the right can wrap once. The total is at most max(0,5k−p)+k+2<2k. Hence some odd residue is still omitted. Multiplying by p collapses its entire wheel, so all filled-wheel prime factors and no others are compulsory.

## Width-eight optimization replay

C,K must be positive even (both C and C+K are gaps), 3∤C for the unit-filler branch, and 3K>C for the depth-eight value to exceed the row-zero threshold C+K. The following verifies all candidates up to the witness maximum 2730. Any prime above 25 misses a residue by cardinality.
```js
const P=[2,3,5,7,11,13,17,19,23];
let best=2730,W=[];
for(let C=2;C+10<=best;C+=2) for(let K=2;C+5*K<=best;K+=2){
 if(C%3===0 || 3*K<=C) continue;
 let sum=0,S=[0];
 for(let i=0;i<24;i++)S.push(sum+=C+(i>=8&&i<16?5:1-i%2)*K);
 if(P.some(p=>new Set(S.map(x=>x%p)).size===p))continue;
 if(C+5*K<best){best=C+5*K;W=[];}
 W.push([C,K]);
}
if(JSON.stringify([best,W])!=="[2730,[[980,350]]]")throw Error([best,W]);
```

The distinction between a locally unchanged first hit and a changed whole-tuple wheel is the same methodological distinction highlighted by the [marked Collatz wedge](https://app.slack.com/archives/C0CR5PHT4LR/p1797430939767039) and the [atlas comparison of two and three cuts](https://github.com/eliottcassidy2000/abstract-structures/blob/c8562de89788b34f2a4708e55397170228f3bde2/concepts/guarded-computation/singleton-clock-homometric-two-cut-decks.md). Here the proof is the intervals, not the analogy. The exact [two-block wheel](https://github.com/eliottcassidy2000/math/blob/aecec2bb469aea08a631fe8e21dd0874fe72a951/research/gilbreath-mixed-pascal-seam-exact-all-prime-wheel-scale.md) supplies the comparison.

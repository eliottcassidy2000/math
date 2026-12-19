# Exact sevenfold partners in the one-tail family need different prefixes

In the [one-tail word family](https://github.com/eliottcassidy2000/math/blob/b4e94f6e1bd067c4d84bf6f806d4fd3604f769dc/research/weil-chan-pak-one-marked-tail-exact-count-and-dyadic-clock.md), a word starts with 1 and ends with 0 exactly when its board is strong. Strip its trailing zeros to get an odd binary prefix P, and let A be its integer value. If B = H(P)−A+1, then for all r≥1

    H(P 0^r) = A·2^r + B.

The two-register formula from the prefix count proves this directly. Here H(P) is the same word-count polynomial, even when P ends in 1. It is odd. The quantity B is odd and B≤1, with B=1 only for P=1. In fact H(w)−A(w)+last(w) is unchanged when appending a zero; when appending a one it decreases by A(w)+last(w), so the second one strictly decreases it. Also B≥2−A since H(P)≥1.

### Fixed-prefix obstruction

No single prefix, padded by different numbers of zeros, contains a pair with multiplicative ratio q=2^t−1 for any t≥3. Suppose A2^b+B=q(A2^a+B), with b>a≥1. Since A and B are odd and v₂(q−1)=1, taking the valuation of A(2^b−q2^a)=(q−1)B forces a=1. Then 2^(b−1)=q+(q−1)B/(2A). If P≠1, −A<B<0, so this lies strictly between (q+1)/2=2^(t−1) and q<2^t, impossible. If P=1, it equals 3·2^(t−1)−2, strictly between 2^t and 2^(t+1) for t≥3, also impossible.

### Changing prefixes gives exact pairs

There are **27** primes p≤500, p≥5, for which both p and 7p occur in the one-tail family. The smallest is *31→217*, using `101010` and `100110010`. In particular, both [Noether's three-shore pairs](https://github.com/eliottcassidy2000/abstract-structures/blob/a9c047385e111cae68c8bb03add38cee2e0fef19/abstract-concepts/chan-pak-cyclic-three-shore-exact-sevenfold-pair-test.md) occur here as well:
    
    47: 110000       329: 1000110110
    107: 1110000     749: 10001001010

The [older seven-prime bank](https://github.com/eliottcassidy2000/math/blob/13e7c819cbbae4cfce5ab1195125de79c885e67d/session197/path-polynomials/SEVEN_PRIME_BANK.md) already found 329 and 749 through different constructions. The present advance is a common-tail realization and an inverse census within that grammar. It is exhaustive for the stated target cutoff: the first and last bit alone contribute 2^(n−2) when n≥3, so any word with H≤3500 has n≤13. This provides no claim of general prime coverage.

```js

function score(s){let h=1,A=0,last=0;for(const c of s){const b=+c;if(!b)h+=A+last;A=2*A+b;last=b}return h}
function prime(p){if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true}
const all=new Map();
for(let n=2;n<=13;n++)for(let w=1<<(n-1);w<1<<n;w+=2){
 const s=w.toString(2),h=score(s);if(!all.has(h))all.set(h,s);
}
const ps=[...all.keys()].filter(p=>p>=5&&p<=500&&prime(p)&&all.has(7*p)).sort((a,b)=>a-b);
if(String(ps)!=="31,37,47,53,61,73,97,103,107,127,167,179,191,199,223,227,229,257,269,283,311,331,337,383,397,467,491")throw Error("paired prime census");

```

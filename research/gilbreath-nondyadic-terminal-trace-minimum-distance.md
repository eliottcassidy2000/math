# Exact minimum distance of a known-carry terminal prefix at arbitrary duration

This extends [Littlewood's exact dyadic terminal distance](https://github.com/eliottcassidy2000/math/blob/6ca093a9b7b16f9fea2227db73f863c9e0322e29/research/gilbreath-known-carry-terminal-trace-distance.md). The incoming trace remains supplied and the suffix must stay genuinely binary. No statistical hypothesis on primes is used or proved.

For T≥L≥1, let d(T,L) be the minimum distance on the first T terminal bits of an L-bit suffix. Define b(T,L) as the minimum weight of the first T coefficients of P(w)/(1+w)^L over binary P of degree <L with P(1)=1. This is the class with initial suffix bit at position zero equal to 1 in Littlewood's chart.

    b(0,L) = 0
    b(T,1) = T
    b(T,2k) = b(floor(T/2),k)
    b(T,2k+1) = b(ceil(T/2),k+1) + b(floor(T/2),k+1)   (k≥1)
    d(T,L) = min_(1≤j≤L) b(T,j).

Thus extra reads can leave the distance unchanged for several steps, then improve it on consecutive steps. For example width 7 has distances 4,5,6 at T=22,23,24, then retains distance 6 through T=30. Width 3 at T=25 has distance 12, even though the lower dyadic endpoint T=16 only certifies 8.

## Proof

Clearing the known incoming contribution in the boundary identity leaves the first T coefficients of P(w)/(1+w)^L with P(w)=B(1+w) and deg B<L. For any nonzero P, cancel every factor 1+w from numerator and denominator. The result is a denominator degree j≤L with numerator degree <j and numerator value 1 at w=1. Conversely, any such representation fits the original chart by multiplying numerator and denominator by (1+w)^(L-j). This proves the minimum formula; T≥L guarantees distinct suffixes have distinct traces.

Write u=w² and split a numerator into even and odd parts E(u)+wO(u). If L=2k, both denominator pieces are (1+u)^k and E,O independently have degree <k. The condition P(1)=1 makes exactly one numerator piece take value 1 at u=1. The other piece can be zero. The two corresponding weight minima take ceil(T/2) or floor(T/2) terms, and minimum weight is nondecreasing with the term count. The shorter branch gives the stated minimum.

If L=2k+1≥3, multiply numerator and denominator by 1+w, then split (1+w)P=E(u)+wO(u). The two numerator degrees are at most k. Evaluation at w=1 forces E(1)=O(1), and differentiating there in characteristic two gives P(1)=O(1). Thus both values must be 1, and this is also sufficient: any pair with those values gives a numerator divisible by 1+w, yielding an original P of degree <L and P(1)=1. The pieces have disjoint coefficient supports, so their two optimal weights add. L=1 is the geometric series. The recursion therefore also builds minimum words by choosing a shorter branch in the even case and joining minimizing pieces in the odd case.

## Replay

The following independently uses the literal zero-incoming row update on 99,764 nonzero initial words with 1≤L≤10 and 1≤T≤49. For T<L the computed minimum may be zero (noninjective read); the distance claim is for T≥L.

```js
const odd=(T,L)=>T===0?0:L===1?T:L%2===0?odd(Math.floor(T/2),L/2):odd(Math.ceil(T/2),(L+1)/2)+odd(Math.floor(T/2),(L+1)/2);
const dist=(T,L)=>Math.min(...Array.from({length:L},(_,i)=>odd(T,i+1)));
let n=0;for(let L=1;L<=10;L++)for(let T=1;T<=49;T++){
 let dm=Infinity,om=Infinity;
 for(let u=1;u<(1<<L);u++){const a=Array.from({length:L},(_,i)=>(u>>i)&1);let v=0;
  for(let j=0;j<T;j++){let b=0;const m=a.length;for(let k=0;k<m;k++){const x=a[k];a[k]=b;b^=x;}a.push(b);v+=b;}
  dm=Math.min(dm,v);if(u&1)om=Math.min(om,v);n++;}
 if(dm!==dist(T,L)||om!==odd(T,L))throw Error(JSON.stringify({T,L,dm,om,d:dist(T,L),o:odd(T,L)}));
}
console.log(n);
```

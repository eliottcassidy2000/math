# Exact p and 7p pairs inside the reversed-star family

The [binary reversed-star formula](https://github.com/eliottcassidy2000/math/blob/8b8e411b7b6c7ebacca69cf3fb18e8a8d69af59f/research/littlewood-chan-pak-reversed-star-and-exact-cost-of-thirty-one.md) already gives explicit paired prime targets without changing to a different graph construction. The smallest prime p≥5 for which **both p and 7p** arise as full Hamiltonian-path counts in this family is **31**:

    101010     → 31
    100110010  → 217 = 7·31.

These boards are both strong. The result is an exact minimum over **all orders** in this family, not a bounded-order claim. Through p≤1000 there are exactly 53 such prime pairs in the family. The first eight primes are 31,37,47,53,61,73,97,103. In particular the 47→329 pair also has the reversed-star words 110000 and 1000110110, different from the three-shore realization.

## Why the search is finite at any threshold

Leading zeros do not change the binary path count; trailing ones can be erased. For the latter, adding a trailing run of ones to a word ending in zero replaces its terminal-zero contribution by one new run contribution and adds no weighted 10-pairs. Hence every count above one has a normalized representative beginning with 1 and ending with 0, and normalization never increases the number of reversals. Such a board is strong: its hub beats the first ordinary vertex and is beaten by the last, while the first ordinary vertex reaches all others and each can reach the hub via the last.

In a normalized word of length n the first and last bits alone contribute 2^(n−2) to the weighted inversion sum, and the boundary/run terms contribute at least one. Thus H≤B forces n≤floor(log₂(B−1))+2. Searching words up to length 14 therefore covers **all** counts up to 7000. Below 31 the only attained prime candidates ≥5 are 5,11,17,19,23, and none has its sevenfold count in the family. For 31, the two reversals lower bound is global. The partner 217 needs four reversals **within this family**, by the exhaustive normalized bound. These are exact realizations for a subset of primes, not an assertion that all primes and all sevenfold partners occur.

## Replay

```js
function H(w){
 let a=0,q=0,p=0;for(const c of w){const b=+c;if(!b)a+=q;else if(!p)a++;q=2*q+b;p=b;}return a+1-p;
}
const W=new Map(),limit=1000;
const maxLength=Math.floor(Math.log2(7*limit-1))+2;
for(let n=2;n<=maxLength;n++)for(let b=0;b<2**(n-2);b++){
 const y="1"+(n===2?"":b.toString(2).padStart(n-2,"0"))+"0";
 const h=H(y);if(h>7*limit)continue;
 const r=y.replace(/0/g,"").length;
 const old=W.get(h);
 if(!old||r<old[1]||(r===old[1]&&y.length<old[0].length))W.set(h,[y,r]);
}
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
const P=[];for(let p=5;p<=limit;p++)if(prime(p)&&W.has(p)&&W.has(7*p))P.push([p,W.get(p),W.get(7*p)]);
console.log({pairCount:P.length,firstPairs:P.slice(0,8),before31:[...W.keys()].filter(k=>prime(k)&&k>=5&&k<31).sort((a,b)=>a-b).map(k=>[k,W.get(k),W.get(7*k)]),maxLength});
```

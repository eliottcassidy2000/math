# An actual-prime directed-bigram alias sharing the wheel through 13

The two [directed-bigram words with distinct local first failures](https://github.com/eliottcassidy2000/math/blob/784fa6c29e3ab39a2ebb25b0e1e55d4dcde76a92/research/gilbreath-consecutive-prime-directed-bigram-order-alias.md) can also be realized on the **same marked wheel** by genuine consecutive primes, without any prime-tuples conjecture. Take these starts:

| Start | Half-gaps | First local depth not equal to 1 |
|---:|---|---:|
| 41,106,270,167 | (1,2,7,6,2,4,6,3) | 2 |
| 43,718,639,927 | (1,2,4,6,2,7,6,3) | 5 |

Both starts are 4967 mod 30030 = 2·3·5·7·11·13. Both spans are 62, both first two gaps and last two gaps agree, and the directed adjacent-pair inventory agrees exactly. Thus even retaining the wheel start through 13 along with the inventory does not determine the local failure depth. This is not the conjecture anchored at prime 2, and it does not yet give an actual trigram alias.

To find these starts, first combine the allowed starting phases for the two words. For example, through 7 their common start class is 137 mod 210; modulo 11 the admissible intersection is the single residue 6; modulo 13 it contains residue 1. Their CRT combination is 4967 mod 30030. A segmented sieve in the progression then marks an index whenever one of the nine desired prime offsets is divisible by a small prime. The final proof below uses only trial division on every integer in the two 63-integer intervals, so no probabilistic primality test, asserted maximal search range or unresolved consecutiveness is needed. Compare the different [common-wheel trigram construction](https://github.com/eliottcassidy2000/math/blob/07537d57e0212366d3b74de95970f5d6ea633a47/research/littlewood-gilbreath-trigram-alias-common-all-prime-wheel.md), whose prime realization is conditional.

```js
const windows=[
 [41106270167,[1,2,7,6,2,4,6,3],2],
 [43718639927,[1,2,4,6,2,7,6,3],5]
];
const prime=n=>{if(n<2)return false;if(n%2===0)return n===2;
 for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;return true;};
const inv=g=>g.slice(1).map((x,i)=>g[i]+":"+x).sort().join(",");
if(inv(windows[0][1])!==inv(windows[1][1]))throw Error("bigram");
for(const [p,g,e] of windows){
 if(p%30030!==4967)throw Error("start residue");
 const O=[0];for(const h of g)O.push(O.at(-1)+2*h);
 const P=[];for(let d=0;d<=O.at(-1);d++)if(prime(p+d))P.push(d);
 if(String(P)!==String(O))throw Error("consecutive primes");
 let a=g.slice(),d=0;while(a[0]===1){d++;a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
 if(d!==e)throw Error("first failure");
}
```

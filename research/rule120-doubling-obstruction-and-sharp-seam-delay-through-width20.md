# Rule 120: exact seam waits through width 20 and a global period bound

The [Fibonacci seam theorem](https://github.com/eliottcassidy2000/math/blob/1181c8081c4626cafbc4d3deff423ca859ae42e4/research/rule120-exact-all-width-fibonacci-transparent-seams.md) identifies every extension that *never* leaks. For a rejected extension, the time when it leaks can be much larger than its width. At width 20, the exact maximum is **113 rows**, attained by 18 words, including the word consisting of a rightmost pair of 1s, then zeroes up to the isolated 1 at the old origin.

## A parity obstruction to consecutive doublings

Read sites from the far-right endpoint toward the origin. The first two coordinates are fixed in the moving frame by zero padding. Thereafter write the triangular map as

    x_j(t+1) = x_j(t) + x_(j−1)(t) x_(j−2)(t)  (mod 2).

Let P_j be the orbit period of the prefix ending at j. The next period is P_j or 2P_j. A doubling at j with previous period T has x_j(t+T)=1+x_j(t), while x_(j−1) is T-periodic. Thus the parity of the AND forcing for the next bit over 2T is the parity of x_(j−1) over T, by pairing t with t+T. If j−1 itself just doubled to T, it has exactly T/2 ones in that interval. When T≥4, its parity is even, so there is no next doubling. **Any three consecutive doublings must be the first three increases 1→2→4→8.** This is about repeated time phases of a named AND input, not just its mean.

For a prefix of n bits let m=n−2≥1. After excluding the first doubling, no three consecutive extensions can all double. There are therefore at most min(m, 1+ceil(2(m−1)/3)) doublings in total, and each orbit period is at most 2 to that exponent. An all-width rejection bound follows: the last pair must show 11 in at most one prefix cycle if it ever does. This bound is not attained by the census in general.

## Exact finite waits

Width w is the distance from the far-right live cell to the pinned old live cell; the prefix contains w+1 bits. At the first time the final pair is 11, the next row is the first strict-wedge discrepancy. Until then the pinned bit stays 1 and the inside matches the old row. Thus the first-hit distance, plus one, is the exact rejection row, for either old guard. In a cycle count both wraparound and all choices of time-zero phase with endpoints 1.

| widths | latest first discrepancy |
|:-|:-|
| 1–5 | 1, 1, 2, 3, 5 |
| 6–10 | 8, 9, 17, 26, 27 |
| 11–15 | 29, 32, 33, 65, 98 |
| 16–20 | 99, 101, 104, 105, 113 |

The whole prefix permutation on 21 bits has maximum orbit size 2048, much larger than the longest marked wait. The distinction resembles the [Gilbreath staircase first-hit issue](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md): a bound on the ambient clock need not be a sharp bound on first arrival at the marked seam. These are Rule 120 results, not a claim about Rule 30 or primes.

## Exact replay

```js
for(let n=2;n<=21;n++){
  const lim=1<<n, seen=new Uint8Array(lim), seamMask=3<<(n-2);
  const ends=1|(1<<(n-1));
  let maxP=0,maxDelay=0,maxima=0,least=0;
  for(let a=0;a<lim;a++){
    if(seen[a])continue;
    let x=a, c=0, seq=[], seam=[];
    do{
      seen[x]=1;seq.push(x);
      if((x&seamMask)===seamMask)seam.push(c);
      c++;x^=(x<<1)&(x<<2)&(lim-1);
    }while(x!==a);
    maxP=Math.max(maxP,c);
    if(!seam.length)continue;
    for(let i=0,j=0;i<c;i++){
      if(j<seam.length&&seam[j]<i)j++;
      if((seq[i]&ends)!==ends)continue;
      const delay=(j<seam.length?seam[j]:seam[0]+c)-i+1;
      if(delay>maxDelay){maxDelay=delay;maxima=0;least=seq[i];}
      if(delay===maxDelay){maxima++;least=Math.min(least,seq[i]);}
    }
  }
  console.log(n-1,maxP,maxDelay,maxima,least);
}
```

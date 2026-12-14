# Uniform direction words rarely cost as much as alternation

Use the [span and peak descent formulas](https://github.com/eliottcassidy2000/abstract-structures/blob/6a68a2f4a2f581ab2071cbe983a9485f91e14d00/abstract-concepts/gilbreath-row-direction-height-permutation-descent-statistic.md). Choose each of the w−1 spatially constant strict directions independently with equal probability. This is uniform on direction words, not on input tapes, admissible selections, or prime gaps.

Write S_w and H_w for the least total span and least largest gap of a word. The exact means are

```
E S_w = 2 w! 2^(−w) Σ_(j=0)^(w−1) 2^j/j!
E H_w = 1 + 2 (w−1)! 2^(−(w−1)) Σ_(j=0)^(w−2) 2^j/j!.
```

For any permutation of t letters exactly one descent word is correct, with probability 2^(−(t−1)). Thus the average descent multiplicity is t!/2^(t−1). Insert this into the atlas formulas and change variables j=w−t or j=w−1−t. Equivalently the total span counts each t-letter injection with precisely 2^(w−t) free continuation words. For five gaps the exact means are 105/2 for span and 20 for peak, compared with maxima 76 and 24.

By the atlas's Niven–de Bruijn comparison, the maximal span is the alternating-word span and the maximal peak is obtained when the tail alternates. Write E_t for the Euler zigzag number. The maxima equal Σ_(t=1)^w binom(w,t)E_t and Σ_(t=0)^(w−1) binom(w−1,t)E_t, respectively. The classic [generating function](https://math.mit.edu/~rstan/papers/altperm.pdf#page=2) is sec z + tan z. Its simple pole at π/2 has principal part 2/(π/2−z); the apparent pole at −π/2 cancels. Subtract the principal part to get an analytic function on a disk of radius strictly greater than π/2. Therefore E_t/t! ~ (4/π)(2/π)^t, with the normalized coefficients bounded. The convolution with 1/j! then gives, by dominated convergence,

```
max S_w ~ (4/π) exp(π/2) w! (2/π)^w
max H_w ~ (4/π) exp(π/2) (w−1)! (2/π)^(w−1).
```

For any fixed fraction α>0, Markov's inequality now bounds the fraction of words with S_w≥α max S_w by O(α^−1(π/4)^w). For H_w the analogous bound has w−1 in the exponent. The exact ratio of the mean to the maximum is asymptotic to (π/2)exp(2−π/2) times the corresponding power. These are upper bounds on the high-cost fraction, not matching lower bounds or prime-gap occurrence estimates.

**Replay.** Independently reconstruct every least tape through width 15, totaling 32,767 words, and sum their spans and peaks over the uniform word bank.

```js
let checked=0,last;
const fact=n=>n?BigInt(n)*fact(n-1):1n;
for(let w=1;w<=15;w++){
 let T=0n,U=0n,maxS=0n,maxH=0n;
 for(let word=0;word<2**(w-1);word++){
  let a=[1n];
  for(let r=w-2;r>=0;r--){
   let b=Array(a.length+1).fill(1n);
   if((word>>r)&1)for(let i=0;i<a.length;i++)b[i+1]=b[i]+a[i];
   else for(let i=a.length-1;i>=0;i--)b[i]=b[i+1]+a[i];
   a=b;
  }
  let s=a.reduce((x,y)=>x+y,0n), h=a[0]>a.at(-1)?a[0]:a.at(-1);
  T+=s;U+=h;maxS=s>maxS?s:maxS;maxH=h>maxH?h:maxH;checked++;
 }
 let v=0n,g=0n;
 for(let j=0;j<w;j++)v+=fact(w)/fact(j)*2n**BigInt(j);
 for(let j=0;j<w-1;j++)g+=fact(w-1)/fact(j)*2n**BigInt(j+1);
 g+=2n**BigInt(w-1);
 if(T!==v||U!==g)throw Error('w='+w);
 last=[w,T.toString(),U.toString(),maxS.toString(),maxH.toString()];
}
console.log({checked,last});
```

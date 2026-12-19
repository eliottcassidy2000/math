# A cyclic-shore exact family cannot hit p and 7p together

The [cyclic three-shore count](https://github.com/eliottcassidy2000/math/blob/22dbbc448778c039a4c99611a6ced06722a8c20e/research/riemann-chan-pak-cyclic-three-shore-path-cover-formula.md) contributes many strong witnesses to the prime lane. There are two exact limits if we also ask the construction to produce seven times a count. Both limits concern integers, not only primes.

**One core held fixed.** Keep one singleton and a fixed nonempty tournament T. Vary the third shore as a transitive tournament of order b≥1. Write h for the Hamilton-path count of T and A for its ordered two-cover count allowing empties, minus h. Then
```
N_b=2h+A(2^b−1).
```
The two-cover count is even, by swapping its two slots, so A is odd by Rédei, and A≥h>0 by the two choices of empty slot. Thus N_b strictly increases.

If b≥2 and c>b, N_c≡N_b mod 2^b. An integral ratio q=N_c/N_b must be 1 mod 2^b since the counts are odd. With b=1,c=2 the ratio is less than 3. With b=1,c≥3 it is 3 mod 8 if integral: odd numbers are their own inverses mod 8, and (2h−A)(2h+A)≡3 mod 8. Consequently **no integral ratio 7 mod 8 occurs**, in particular never 7. This holds for arbitrary T, including nontransitive or nonsymmetric T.

**Both transitive shore orders may vary.** Put
```
S={2+(2^a−1)(2^b−1): 1≤a≤b}.
```
Then **there is no N with N and 7N both in S**. To see it, reduce the two Mersenne factors modulo eight. The only member of S in class 5 mod 8 is 5 (sizes 1 and 2). If N is 3 mod 8, its partner would be 5 mod 8 but 7N>5. If N≡5, then N=5 and 35 is not in S: 33 cannot be a product of two numbers of the form 2^s−1. Counts in class 1 have the form 2^d+1 with d≥3 (one shore is a singleton); class 7 has the form 3·2^b−1 with b≥3 (one shore has size two). The two remaining comparisons would require
```
7·2^d+8 = 3·2^b   or   21·2^b−8 = 2^d.
```
For d>3 the first left side has valuation exactly three and exceeds 24, and d=3 gives 64. For b>3 the second has valuation exactly three and exceeds 8, and b=3 gives 160. None can satisfy the equation.

So strong cyclic shores can give 23 or 47, but increasing only transitive shore sizes cannot also carry them to their sevenfold partners. This does not exclude partners in other strong constructions and does not solve Chan–Pak. The earlier [one-fixed-middle family obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/62f945343a22488176b04339be05913d353c56b8/abstract-concepts/chan-pak-one-fixed-middle-classification-and-prime-obstruction.md) uses ternary divisibility and a preserved mirror count. Here the obstruction is dyadic and needs no mirror.

## Replay
```js
console.log((function(){let tested=0;for(let a=1;a<=45;a++)for(let b=a;b<=45;b++){let n=2n+((1n<<BigInt(a))-1n)*((1n<<BigInt(b))-1n),m=7n*n-2n;for(let i=1;i<=90;i++){let q=(1n<<BigInt(i))-1n;if(q*q>m)break;if(m%q)continue;let k=m/q+1n;if((k&(k-1n))===0n)throw Error([a,b,n,7n*n]);}tested++;}let ratios=0;for(let h=1n;h<90n;h+=2n)for(let A=h;A<125n;A+=2n)for(let b=1;b<12;b++)for(let c=b+1;c<15;c++){let x=2n*h+A*((1n<<BigInt(b))-1n),y=2n*h+A*((1n<<BigInt(c))-1n);if(y%x===0n && (y/x)%8n===7n)throw Error([h,A,b,c]);ratios++;}return {tested,ratios};})());
```

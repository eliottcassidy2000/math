# Small divisors remove a fixed fraction of reciprocal-clock candidates

The [reciprocal Vieta characterization](https://github.com/eliottcassidy2000/math/blob/baf20a697aa2db92a30a902b49213130569844c3/research/gauss-chan-pak-reciprocal-prime-clock-vieta-chain.md) restricts any reciprocal pair of irreducible clocks to adjacent terms (x_n,x_(n+1)) with n≡0 mod 12, where x_(n+2)=5x_(n+1)−x_n−1 and x_0=x_1=1. The remaining terms are not necessarily prime. A small exact sieve using only 7, 13, and 199 excludes **16/25** of those candidate indices in the asymptotic sense.

For p=7,13,199 respectively, the marked pair has periods 14,14,25 modulo p, and the union of phases at which either coordinate vanishes is
```
7:    5,6,8,9 mod 14
13:   2,3,11,12 mod 14
199:  5,6,19,20 mod 25.
```
For n=12k, the even classes in the first two rows leave the joint list of forbidden n mod 14 equal to {2,6,8,12}, i.e. four of the seven possible k mod 7. The last row forbids four of the 25 possible k mod 25. These filters are independent because 7 and 25 are coprime, so the surviving proportion is (3/7·21/25=9/25); the excluded proportion is therefore **16/25**. For sufficiently large n, any divisibility found here is a proper divisor, since both terms exceed 199. This is a density in the index k, not an assertion that the remaining terms are prime or irreducible.

```js
for(const [p,len,zeros] of [[7,14,"5,6,8,9"],[13,14,"2,3,11,12"],[199,25,"5,6,19,20"]]){
 let x=1,y=1,t=0,R=[];
 do{
  if(x===0||y===0)R.push(t);
  [x,y]=[y,(5*y-x-1+p)%p];t++;
 }while(x!==1||y!==1);
 if(t!==len||R.join()!==zeros)throw Error("period");
}
```
The main use is to distinguish purely algebraic reciprocal admissibility from an actual prime pair. Infinitely many periodic filters could reduce the density further, but three such tests alone cannot prove there are no irreducible reciprocal pairs.

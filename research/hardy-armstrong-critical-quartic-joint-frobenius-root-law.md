# Correlated or independent Frobenius root counts on the Armstrong quartic boundary

The [critical quartic sieve](https://github.com/eliottcassidy2000/math/blob/da210a49a48336df8949f54d3ef832976da2ffb6/research/littlewood-armstrong-critical-quartic-prime-pattern-sieve.md) needs only mean root counts and disjointness away from finitely many primes. It does not need independent splitting fields. The full root-count law has a concrete independence test and an exact correlated example on the same boundary.

Write Y=2k²+2, F=Y²−3, G_d=Y²+d² for positive odd d, and ignore the finitely many primes of bad reduction or dividing a prescribed carry progression. Roots of F generate Q(i,√3): they are ±i(√3±1)/2. Thus F has four roots precisely at primes 1 mod 12, and zero at the other good primes. For G_d the two radicands over K=Q(i) are α_d=(−2+id)/2 and its conjugate, of norm (d²+4)/4. At inert primes there are no roots. At split primes the root count is 2 times the number of those two radicands that are squares.

## Exact Gaussian independence criterion

The 2m Gaussian square classes from m digits are independent **if and only if** the m rational square classes d²+4 are independent. Indeed any Gaussian square relation with exponents (a_d,b_d) induces by norm a rational relation with exponents a_d+b_d mod 2. If the rational classes are independent this forces a_d=b_d at every digit. The relation then consists of positive rational norms, and a positive rational is square in Q(i) iff square in Q, so all exponents vanish. Conversely a rational relation gives a Gaussian relation by taking conjugate pairs. The additional class 3 is independent whenever the Gaussian classes are: the Gaussian prime (3) is inert, has odd valuation on 3, and valuation zero on all the radicands because 3 never divides d²+4.

By the [Chebotarev density theorem](https://websites.math.leidenuniv.nl/algebra/Lenstra-Chebotarev.pdf), in the independent case the split-prime Frobenius is uniform in the sign group over Q(i). Root-count events are conjugation-invariant (conjugation exchanges the two signs at each digit). Conditional on primes 1 mod 4, the root counts are **independent**: 4 times a fair bit for F, and 2 times a Binomial(2,1/2) for each G_d. Unconditionally they are *not* independent: the inert half gives all zeros at once. Each count has mean one, and every distinct pair of counts has covariance one. For d=1,3,9,27,81 the rational independence test is certified successively by 5,13,17,733,101: each is an odd-multiplicity prime of the new norm not occurring in earlier norms.

## A perfect correlation with no common roots

Take d=1 and d=11, giving critical shifts 4 and 124. Since
```
(−2+i)^3 = −2+11i,
α_11 = α_1 · (−2+i)^2,
```
the two radicand signs are identical, branch by branch, at every good split prime. Both quartics have zero roots at good inert primes. Their root **counts coincide** at every good prime, yet their root sets are disjoint away from primes dividing 120, because G_11−G_1=120. The carry d|2k²+1 is soluble for d=11; at p=11 it gives Y=1 and leaves F,G_1,G_11 nonzero. At other good split primes Y=0 is admissible, and at inert primes k=0 works; at p=3 the values at k=0 are also nonzero for this example. Thus the example is not merely an inconsistent carry prescription.

The shared trace even has a Pell explanation. If x²+xy−y²=1 then
```
(−2+i)(x+iy)^2 = −2+i(1−5xy).
```
So d=|1−5xy| has the same unordered Gaussian square classes as d=1. Iterating (x,y)→(x+y,x+2y) preserves the form; every third iterate of (1,0) returns to its parity class, supplying infinitely many odd d with this quartic trace. This last statement is about quartics, not admissibility of all their Armstrong carry progressions.

The mean sieve dimension counts *distinct local excluded residues*, not independent trace fluctuations. This example separates the two sharply; it does not assert any simultaneous primality or signed prime correlation.

```js
const A=[1,3,9,27,81],W=[5,13,17,733,101],hist=Array.from({length:5},()=>[0,0,0,0,0]);
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
for(let i=0;i<A.length;i++){
 const d=A[i],p=W[i],N=d*d+4;
 if(!prime(p)||N%p||N%(p*p)===0||A.slice(0,i).some(x=>(x*x+4)%p===0))throw Error("witness");
}
for(let p=5;p<10000;p++)if(prime(p)&&p!==5&&p!==11){
 let f=0,g1=0,g11=0;
 for(let k=0;k<p;k++){const Y=(2*k*k+2)%p;
  f+=+(Y*Y%p===3%p);g1+=+((Y*Y+1)%p===0);g11+=+((Y*Y+121)%p===0);}
 if(f!==(p%12===1?4:0)||g1!==g11)throw Error([p,f,g1,g11]);
}
```

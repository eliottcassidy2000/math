# Fixed cheap-carry budgets: typical and average Pascal rows differ exponentially

In the [Chapter 15 carry-gap bound](https://github.com/eliottcassidy2000/math/blob/a82dca8f13ac782b7de3f5b3c0ee1d66d2d3d59e/research/erdos-bsd-exact-binomial-carry-gaps-finite-staircase.md), a spacing guarantee controls rounding to a binomial term of affordable q-adic valuation. Here is the separate abundance guarantee. Let C_c(K) count j from 0 through K with v_q(binomial(K,j))≤c, for a fixed prime q and fixed nonnegative integer c.

* For K uniform on 0,…,q^m−1, the typical size is exp(m log(q!)/q+o(m)) in probability.
* Put a=q(q+1)/2 and b=q(q−1)/2. The exact leading average is
```
E C_c(K) ~ ((q+1)/2)^m · ((b/a)^2 m)^c / c!,
```
where for c=0 the formula is exact without the asymptotic symbol.

Thus the average exponential rate is strictly larger for every prime q. For q=2, at any fixed carry budget, the typical exponential base is √2 and the average base is 3/2. A fixed budget multiplies the average by a polynomial and does not erase this distinction.

## The marked borrow transfer

Process the m digits of K from least to most significant. For digit x the matrix with incoming and outgoing borrow states in {0,1}, counted with z per outgoing borrow, is
```
T_x(z) = [ [x+1, (q−1−x)z], [x, (q−x)z] ] .
```
Start and end with borrow zero. The (0,0) entry of the ordered product has coefficient of z^j equal to the number of indices with exactly j borrows by Kummer's rule (here j in this sentence denotes the count, not the index). The constant coefficient is ∏(x+1). For a prescribed set of i outgoing-borrow positions, each non-borrow position offers at most x+1 choices and every borrow position offers at most q. Ignoring the final-borrow constraint only enlarges the count. Consequently
```
C_0(K) ≤ C_c(K) ≤ C_0(K) Σ_(i=0..c) binom(m,i) q^i .
```
With uniform K its digits are iid uniform. The law of large numbers applied to log(x+1) proves the typical statement, since the extra factor has logarithm O_c(log m). At q=2 the no-borrow support is the ordinary Pascal/Rule 90 support. The inequality shows exactly what retaining up to c additional valuation levels can and cannot change about its typical exponent, without identifying it with actual prime-gap parity.

For the average, sum T_x over digits to obtain
```
T(z) = [ [a, bz], [b, az] ] .
```
The total generating function over all rows is (T(z)^m)₀₀. At z=0 its leading eigenvalue is a (simple), the other is zero, and the leading projection has (0,0) coefficient 1. The characteristic equation is λ²−a(1+z)λ+(a²−b²)z=0, so λ(z)=a+(b²/a)z+O(z²). Expand at z=0 with c fixed. For sufficiently large m the smaller eigenvalue to the mth power does not contribute through degree c. The leading contribution at degree c is a^m binom(m,c)(b²/a²)^c, and all other contributions are O(a^m m^(c−1)) for c≥1. The lower powers of z do not change the leading term of the cumulative count. Divide by q^m. Strict arithmetic-geometric mean for 1,…,q separates the two exponential bases.

The [max-gap law](https://github.com/eliottcassidy2000/math/blob/a82dca8f13ac782b7de3f5b3c0ee1d66d2d3d59e/research/erdos-bsd-exact-binomial-carry-gaps-finite-staircase.md) answers where the cheap powers can be found, this note answers how many there are, and the [phase-aware gap clock](https://github.com/eliottcassidy2000/math/blob/b72074ad650f95e1a3da8580c6b67b1bb5365246/research/weil-gilbreath-literal-gap-mismatch-phase-clock.md) is a different example where the transition state is essential. This neither improves the arithmetic comparison lemma by itself nor proves a distribution for actual primes.

## Replay against direct factorial valuations

```js
function carry(N,q){
 const d=[];for(let a=N;a;a=Math.floor(a/q))d.push(a%q);
 let A=[1n],B=[0n];
 for(const x of d){
   const u=Array(A.length+1).fill(0n),v=u.slice();
   for(let i=0;i<A.length;i++){
    u[i]+=BigInt(x+1)*A[i]+BigInt(x)*B[i];
    v[i+1]+=BigInt(q-1-x)*A[i]+BigInt(q-x)*B[i];
   }
   A=u;B=v;
 }
 return A;
}
function val(N,j,q){let v=0;for(let z=q;z<=N;z*=q)
 v+=Math.floor(N/z)-Math.floor(j/z)-Math.floor((N-j)/z);
 return v;
}
for(const q of [2,3,5,7,11])for(let N=0;N<=200;N++){
 const got=carry(N,q), want=got.map(()=>0n);
 for(let j=0;j<=N;j++)want[val(N,j,q)]++;
 if(got.some((x,i)=>x!==want[i]))throw Error('digit polynomial');
}```

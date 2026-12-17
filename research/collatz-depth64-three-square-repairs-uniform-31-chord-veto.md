# One prime vetoes the raw square chord for all three repaired Collatz cylinders

[Fermat's depth-64 repairs](https://github.com/eliottcassidy2000/math/blob/a00b43332b1f51175e0b961ef1632fd08b6ce493/research/fermat-collatz-length-15-square-veto-and-first-length-24-repair.md) give three shorter-source square families on their own dyadic cylinders, with shortest square-admitting inverse words of lengths 24, 27, 30. All share marked forward landing 61. Here the requested extra square mark is the **raw chord** n+T^61(n), evaluated at the same lift. It is impossible on all three cylinders, even with an unbounded search for a different square rival at that same landing.

Write n=X+2^64u for one cylinder. In all three cases the forward prefix contains exactly 39 odd steps. Consequently
```
T^61(n)=T^61(X) + 8·3^39 u,
n+T^61(n) = X+T^61(X) + 8(2^61+3^39)u.
```
The coefficient of u vanishes modulo 31: 2^61≡2 and 3^39≡−2. The three constant residues are, in length order, **21, 12, 29**, none a square mod 31. This veto depends only on the forward cylinder and marked landing, so changing, replacing, or lengthening the rival cannot help. Choosing the Pell coordinate after selecting the repaired square rival cannot help either. By contrast, the existing squares on the rivals remain valid.

For the first and third individual repairs one can already get conditional joint vetoes from smaller prime powers: mod 25 for the length-24 receipt and mod 49 for the length-30 receipt. Those use the specified rival expression. Mod 31 removes even that dependency and rejects all three raw chords at once.

```js
const X=[13791270399842975739n,12980778509520601083n,12068975132907929595n];
const squares=new Set(Array.from({length:31},(_,i)=>BigInt(i*i%31)));
for(let j=0;j<X.length;j++){
 let n=X[j],y=n,k=0;
 for(let i=0;i<61;i++)if(y%2n){k++;y=(3n*y+1n)/2n;}else y/=2n;
 if(k!==39 || (2n**61n+3n**39n)%31n!==0n ||
    (n+y)%31n!==[21n,12n,29n][j] || squares.has((n+y)%31n))throw Error(j);
}
const table=[
 [25n, 0n,2n,20n,9n],
 [49n,17n,15n,44n,24n]
];
for(const [p,b,a,d,c] of table){
 let S=new Set();for(let x=0n;x<p;x++)S.add(x*x%p);
 for(let u=0n;u<p;u++)if(S.has((b+a*u)%p)&&S.has((d+c*u)%p))throw Error("conditional veto");
}
```

The argument suggests a reusable forward-chord prefilter: for a dyadic horizon H, a landing t and o odd steps to that landing, test only prime divisors of 2^t+3^o for all-lift residue invariants (discard primes dividing 2). If a nonsquare residue is found, no reverse arm on that cylinder can supply the raw square. For landing 61 this is a prefilter on any dyadic word with 39 odds, not a Collatz descent theorem.

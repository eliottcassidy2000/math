# A uniform angular exclusion for a second Fermat hypotenuse address

Let U=2^(2^(n−1)), so F_n=U²+1. The [Berggren uniqueness theorem](https://github.com/eliottcassidy2000/math/blob/40caef0339cf5c93e2d32228a17d2c00d818dc84/05-knowledge/results/fermat_bott_simplex_pollock_20261209.md) says that F_n is composite exactly when this hypotenuse has a second primitive Pythagorean address, for n≥1. Here is a new bound on where a second address can sit.

Write the corresponding positive coprime Euclidean parameters as A≥B, so A²+B²=U²+1. The canonical parameters are (U,1). For any other parameters put h=U−A≥1. Then
```
B² = 1+2Uh−h².
```
For every n≥8, we must have **h≥492**. For every n≥14, we must have **h≥67260**. In particular at n≥14 the smaller parameter satisfies B²≥1+67260(2U−67260). This follows from monotonicity of the displayed quadratic for 0≤h≤U, and excludes a nontrivial angular neighborhood of the canonical node uniformly over all later indices. It does not produce a second node.

## The fixed wheel acts on the offset, not on the Fermat index

For each selected prime p dividing F_j, when n≥j+2 we have U≡1 mod p (the exact order of 2 modulo p is 2^(j+1)). Therefore B²≡2−(h−1)² mod p. This can exclude a fixed offset for **all** those n, despite the fact that p itself cannot divide any of those later F_n. The [Fermat factor registry](https://www.fermatsearch.org/factors/faclist.php) supplies the candidate primes; the replay certifies each small prime and the relevant power independently.

At 2, for h in the checked range and h≥2, v₂(1−h²)+3 < 129 ≤ v₂(2U) at n≥8. Thus the dyadic square test uses exactly the valuation and odd part of 1−h². At h=1 the candidate B²=2U has odd valuation and is impossible. The optional neighboring-square test below excludes cases in which 2h is a square: when h≤67260 and n≥8, B² lies strictly between (sqrt(2hU)−1)² and 2hU, since h²−1<2sqrt(2hU)−1 and 1−h²<0. So the first surviving offset is a limit of the stated sieve, not a realizability assertion.

## Exact replay

```js
const P=[[0,3],[1,5],[2,17],[3,257],[4,65537],[5,641],[5,6700417],
 [6,274177],[9,2424833],[10,45592577],[11,319489],[11,974849],
 [12,114689],[12,26017793],[12,63766529]];
const mod=(a,p)=>(a%p+p)%p;
function pow(a,e,p){let z=1n;for(a=mod(a,p);e;e>>=1n,a=a*a%p)if(e&1n)z=z*a%p;return z;}
for(const [j,x] of P){
 for(let q=2;q*q<=x;q++)if(x%q===0)throw Error("not prime");
 if(pow(2n,1n<<BigInt(j),BigInt(x))!==BigInt(x-1))throw Error("order");
}
function first(n,bound){
 const ps=P.filter(([j])=>j+2<=n).map(([,p])=>BigInt(p));
 for(let h=2n;h<=bound;h++){
  let a=1n-h*h, v=0;
  while(a%2n===0n){a/=2n;v++;}
  if(v%2||mod(a,8n)!==1n)continue;
  if(ps.some(p=>{const z=pow(2n-(h-1n)**2n,(p-1n)/2n,p);return z!==0n&&z!==1n;}))continue;
  const b=BigInt(Math.floor(Math.sqrt(Number(2n*h))));
  if(b*b===2n*h)continue;
  return h;
 }
 return null;
}
if(first(8,492n)!==492n || first(14,67260n)!==67260n)throw Error("offset");
```
The method is a uniform geometric exclusion rather than a finite factor search in n. To exclude later primality using Pythagorean directions, one still needs a second address in the large region outside this excluded neighborhood, or an independent arithmetic construction.

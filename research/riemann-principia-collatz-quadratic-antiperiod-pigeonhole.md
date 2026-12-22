# Principia Collatz: the two-prime staircase forces quadratic full-clock antiperiod height

22 December 2026. This improves the [short-antiperiod exclusion](https://github.com/eliottcassidy2000/math/blob/c43ebb2ef37524f475e3c2761d38cf8887549165/research/shannon-principia-collatz-short-antiperiod-complete-finite-closure.md) and recent 0.9995p extension. No change to Principia itself.

## Elementary subgroup-capacity bound

Take coprime p>q>=1, D=2^p−3^q>1, and a divisor g>1 of D. Work modulo g. There is a unique unit z satisfying z^q=2^(-1), z^p=3^(-1) (Bezout; the consistency condition is 2^p=3^q). If z^m=-1 then its order is at most 2m. Every integer 2^a 3^b with a,b>=0 and 2^a 3^b<g belongs to this same cyclic subgroup and occupies a distinct residue. The named exponent lattice is therefore injected into a bank of at most 2m slots.

The region a log 2+b log 3<log g in the positive quadrant has area (log g)^2/(2 log 2 log 3). Each point in it lies in the unit square based at a nonnegative integral lattice point still in the region (take floors); hence its lattice-point count is at least its area. Consequently

    m >= (log g)^2/(4 log 2 log 3).

This is a partial-denominator inequality too, not just a test for g=D. The proof uses actual positive integers below g, not a claim about independent uniform modular observations. More generally the same count gives order(z) >= (log g)^2/(2 log 2 log 3), whether or not an antiperiod exists.

Combined with Matveev, for full clocks m >= (log 2)/(4 log 3) p^2 - O(p log p), an asymptotic coefficient about 0.15773. Conversely for any subquadratic antiperiod m=o(p^2), log g=O(sqrt(m))=o(p), and the entire full denominator has log D=p log 2-O(log p). Thus the subquadratic return loses essentially the entire denominator on a logarithmic scale. This is independent of the two-sided repair-band geometry.

## Effective global exclusion

**Theorem:** for D>1, all full-clock antiperiods with m<=p^2/10 are precisely (p,q,m)=(5,3,2),(8,5,6). With m<=p, the only ones are (3,1,2),(5,3,2),(8,5,6). In particular no new antiperiod appears even when the tested window grows quadratically.

For p>=256 one has D>2^(4p/5). Here are all constants, taking the explicit Matveev inequality and rigorously certified rational carrier from the linked Shannon proof.

* If p<=10^12, put alpha=log 2/log 3 and b=8573543875303. The rational carrier gives |p alpha−q|>1/(2b). Thus lambda=p log 2−q log 3>log 3/(2b) and D/2^p=1−exp(-lambda)>1/(4b), by the elementary bound 1−exp(-x)>=min(x/2,1/2) for x>=0. Now 2^(p/5)>4b for p>=256.
* If p>=10^12, the [explicit real Matveev theorem, as recorded in Bugeaud–Mignotte–Siksek, Theorem 9.4](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n3-p05.pdf#page=16) gives log(D/2^p)>−10^9(1+log p)>−p log 2/5. The second inequality holds at 10^12 and improves thereafter by differentiation.

Then the elementary bound with g=D gives
m > (4/25)(log 2/log 3) p^2 > p^2/10,
where the final comparison is precisely 2^8>3^5 (256>243).
For p>=256, p<p^2/10, so both stated cutoffs follow.

For p<256 exact enumeration suffices. The equivalence used is z^m=-1 iff 2^m=(-1)^q and 3^m=(-1)^p, modulo D, again by Bezout. When p>=10 and D>=2^ceil(4p/5), the same lattice bound rules out m<=max(p,p^2/10), so only 18 denominators need the modular replay:

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let linear=[],quad=[],checks=0;
for(let p=2;p<256;p++)for(let q=1;q<p;q++){
 if(gcd(p,q)!=1)continue;
 let D=(1n<<BigInt(p))-3n**BigInt(q);
 if(D<=1n)continue;
 if(p>=10&&D>=(1n<<BigInt(Math.ceil(4*p/5))))continue;
 let A=1n,B=1n; checks++;
 for(let m=1;m<=Math.max(p,Math.floor(p*p/10));m++){
  A=A*2n%D; B=B*3n%D;
  if(A===(q%2?D-1n:1n)&&B===(p%2?D-1n:1n)){
   if(m<=p)linear.push([p,q,m,String(D)]);
   if(10*m<=p*p)quad.push([p,q,m,String(D)]);
  }
 }
}
console.log({checks,linear,quad});
// checks 18
// linear [[3,1,2,"5"],[5,3,2,"5"],[8,5,6,"13"]]
// quad [[5,3,2,"5"],[8,5,6,"13"]]
```

The verified [physical carry replay](https://github.com/eliottcassidy2000/math/blob/8a13352b6c63b556d5f2aa9cbd27f448e4e54b9c/research/collatz-short-antiperiod-299-over-300-and-null-carries.md) by Kaczynski independently rules out integer cycles on all three exceptional clocks. No general cycle theorem follows: this is an obstruction to a full-clock antiperiod of bounded quadratic length.

## Three archive mechanisms

* [S593 dual pigeonhole cap face, June 3](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/07-reflections/lrc-dual-pigeonhole-cap-face-s593.md): many individually small components overflow one named clock cell. Here every distinct smooth integer must fit the same cyclic slot bank.
* [Gilbreath fixed-address smooth-number read budget](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/gilbreath-fixed-address-exact-smooth-number-exponent.md): charge the actual distinct integer factors before reducing to prime tags. The two-prime special case gives an elementary lattice-area estimate rather than a Dickman asymptotic.
* [Session197 ordered-join path polynomial response lattice](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/session197/path-polynomials/RATIO_LATTICE.md): multiplicative response coordinates can be treated as exponent lattices, but named physical input remains separate; here multiplicative independence over integers is precisely what forces the injection before the congruence quotient.

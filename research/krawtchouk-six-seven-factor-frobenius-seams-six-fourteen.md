# A factor-by-factor Frobenius obstruction for the last six/seven branch

The [fixed six/seven shell bank](https://github.com/eliottcassidy2000/math/blob/29c17b5b1829211dd522993db04aca10fe51e6e9/research/krawtchouk-six-seven-bank-real-secant-plus-prime-powers.md) has only the equal-linear rescaling branch left. The [Subspace-Theorem argument](https://github.com/eliottcassidy2000/math/blob/264c23c71c5e275b1352b50291899f64677970bc/research/krawtchouk-six-seven-rescaled-collisions-finite-by-subspace-theorem.md) already proves finiteness, ineffectively. Here is a separate usable obstruction: **every prime factor of either m−6 or m−14 has to pass a local cubic root test**. At triangular dimensions this gives a sieve of dimension at least 1/3 for the orders not excluded by these factor tests. This does not give a last-exception bound.

## The determinant factors at two small dimensions

Use H=u²+v² and Z=uv, with A=15m−40, B=45m²−210m+184, C=−15m(m−2)(m−4), D=21m−70, G=105m²−630m+784. The two equations from the rescaling branch are
```
Z² = H²−DH+G,
(H−A)Z²+[(D−A)H+B−G]Z−C = 0.
```
The first alone factors as
```
(2H−D−2Z)(2H−D+2Z) = 21(m−6)(m−14).
```
If an odd prime p divides m−a for a=6 or 14, put X=H−D/2 in F_p. At that prime Z is either X or −X. Substitute into the second equation to obtain one cubic from the corresponding row:
```
a= 6:   X³−16X²−72X+720       or   X³−28X²+72X+720;
a=14:   X³−4X²−432X+25200     or   X³−112X²+432X+25200.
```
A prime at which both cubics in a row are irreducible is forbidden in m−a. This is a prime-by-prime restriction: no cancellation between two forbidden factors can repair it. For actual shell addresses we can strengthen the local test further by requiring both D/2+3X and D/2−X to be squares mod p, since these are H±2Z in some order. The density calculation below does not use that extra condition.

The first forbidden primes p>7 for m−6 include 47, 61, 67, 137, 179, 181 and 311. For m−14 with 113 square mod p, they include 131, 139, 211, 227, 277, 283 and 311. For example, an order index t≡4 or −3 mod 47 cannot be an exception, no matter how large t is.

## A growing sieve, not just one CRT table

The four cubics are irreducible modulo 7, 7, 17, 13 respectively, hence irreducible over Q. Their discriminants, after stripping the common square 2⁸3², are 17·397, 13·857, −6957611 and 1451·31271. In each row the two nonsquare classes are distinct, so the two S₃ splitting fields intersect trivially. Indeed a nontrivial common Galois quotient of two S₃ groups must contain the common quadratic quotient, which would identify their discriminant fields. A Frobenius is a 3-cycle in each field with density (2/6)²=1/9 by [Chebotarev](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko.pdf). In the second row adjoining Q(√113) gives an independent C₂ factor: the only quadratic characters of S₃×S₃ are the two sign characters and their product, none having squareclass 113. Thus the second forbidden set intersected with (113/p)=1 has density 1/18.

With m=t(t−1)/2, m−6=(t−4)(t+3)/2. Off the finite bad set, each first-row prime thus forbids 2 t classes. For m−14, the discriminant of t²−t−28 is 113, so each second-row prime in the specified quadratic split class also forbids 2. When a prime belongs to both sets these classes are disjoint, because 6 and 14 differ by 8. Consequently the sum of local class counts divided by p is (2/9+1/9)log log z+O(1). Use the fixed-field Chebotarev prime number theorem and partial summation for the bounded remainder. A standard [upper-bound sieve in fractional dimension](https://www.impan.pl/shop/publication/transaction/download/product/102606?download.pdf=) gives O(T/(log T)^(1/3)) surviving indices t≤T. Here the lattice counts for each squarefree modulus are T times the multiplicative residue-class fraction plus O(number of forbidden CRT classes); that error is admissible at a sufficiently small fixed power of T. This is an effective constraint on each candidate factorization, not an improvement on finiteness itself.

## Modular replay

```js
console.log((()=>{
const f=[[-16,-72,720],[-28,72,720],[-4,-432,25200],[-112,432,25200]];
const primes=[];for(let p=2;p<400;p++)if(primes.every(q=>p%q))primes.push(p);
function roots([a,b,c],p){return Array.from({length:p},(_,x)=>x).filter(x=>(((x+a)*x+b)*x+c)%p===0);}
return {witness:f.map(g=>primes.find(p=>!roots(g,p).length)),
ban6:primes.filter(p=>p>7&&f.slice(0,2).every(g=>!roots(g,p).length)).slice(0,7),
ban14:primes.filter(p=>p>7&&p!==113&&f.slice(2).every(g=>!roots(g,p).length)&&Array.from({length:p-1},(_,x)=>x+1).some(x=>(x*x-113)%p===0)).slice(0,7)};
})());
```

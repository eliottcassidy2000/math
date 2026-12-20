# Every robust Paley ramp packet has many extensions

Fix finitely many even single-seam shifts that already pass the robust marked test at every odd prime. Include the tests X and 10−X from the two-ramp chart. To extend this packet, add X+4d and require all tested arguments to be nonsquares at the *same* X modulo each p. Among 0≤d≤D the number of extensions is asymptotic to
```
D/(2K sqrt(log D)) · product_p w_p ,
```
where K is the Landau–Ramanujan constant, all but finitely many w_p are 1, and every factor is positive. For the packet with existing nonzero shift **24**, the product is **784/220779**. So its count is (392/(220779 K)) D/sqrt(log D). Equivalently, of robust one-shift candidates the asymptotic fraction that also joins shift 24 is **350/8991**, about 3.89%. This strengthens the [arbitrarily large finite packet construction](https://github.com/eliottcassidy2000/math/blob/c57add6edd71af91448170b95061ca734d799a56/research/gilbreath-joint-triangular-ramp-all-prime-shift-classification.md) to an abundance statement for *any* already robust packet.

## Why the product is finite and positive

With T=2d+5, an opposing-slope collision can occur only when p divides T; if p is 3 mod 4 the two nonsquare demands are then incompatible. The old packet already excludes all its own opposing-slope collisions at such primes. Thus T must have only split prime factors (1 mod 4), and if it does, all coincident root tests are compatible: coincident equal slopes give duplicate tests, as do coincident opposite slopes at primes 1 mod 4. Remove duplicates.

After removal, let m be the number of remaining roots, and fix their requested signs. Expanding the simultaneous indicator, each nonconstant subset term is a quadratic-character sum of a squarefree polynomial with distinct roots. The [Weil character-sum estimate](https://web.math.princeton.edu/~nalon/PDFS/aghp4.pdf#page=9) gives the lower bound
```
p/2^m − [2^(m−1)(m−2)+1] sqrt(p)/2^m − m
```
on the phase count: singleton sums vanish, and deleting the roots costs at most m. For fixed packet size this is positive for all sufficiently large p, uniformly in the marks. For smaller p let B_p be the set of T residues for which the full packet plus new test passes, and put
```
w_p = |B_p|/p       if p≡1 mod4,
w_p = |B_p|/(p−1)   if p≡3 mod4.
```
Every B_p is nonempty because making the new test duplicate X (d=0, T=5) preserves the existing packet. At a prime 3 mod 4, B_p excludes zero, so that duplicate also has nonzero weight. The [split-semigroup residue law](https://github.com/eliottcassidy2000/math/blob/ce2314a79a880c0ae69f51c736f85585370ab0ee/research/erdos-gilbreath-paley-joint-ramp-shift-classification.md) gives total split-only count Y/(4K sqrt(log Y)); at a split prime the residue is uniform including zero, and at an inert prime it is uniform over nonzero residues. Use Y=2D+5 and remove the finitely many already existing shifts. This yields the formula.

## The packet already containing shift 24

By the [four-sign cutoff and replay](https://github.com/eliottcassidy2000/abstract-structures/blob/8e09d87cca597525a68a6b88985704c588d78383/abstract-concepts/gilbreath-four-paley-tests-shared-ramp-start.md), it suffices to test primes through 103. The nontrivial factors have numerators and denominators
```
p:    3  5  7  11  13  17  19  23  31  37  41  43
num:  1  2  3   5   6   8  14  11  28  35  40  41
den:  2  5  6  10  13  17  18  22  30  37  41  42
```
The test counts T residues with X, 10−X, X+96, X+2T−10 all nonsquares. The following verifies the finite product exactly.
```js
const primes=[];
for(let p=3;p<=103;p+=2)if(!primes.some(q=>q*q<=p&&p%q===0))primes.push(p);
const mod=(x,p)=>(x%p+p)%p,gcd=(a,b)=>b?gcd(b,a%b):a;
let A=1n,B=1n;
for(const p of primes){
 const q=new Uint8Array(p);
 for(let i=0;i<p;i++)q[i*i%p]=1;
 const base=Array.from({length:p},(_,x)=>x).filter(x=>
   [x,10-x,x+96].every(a=>!q[mod(a,p)]));
 const k=Array.from({length:p},(_,t)=>t).filter(t=>
   base.some(x=>!q[mod(x+2*t-10,p)])).length;
 A*=BigInt(k);B*=BigInt(p%4===1?p:p-1);
 const g=gcd(A,B);A/=g;B/=g;
}
if(A!==784n||B!==220779n)throw Error([A,B]);
```
In tournament language this counts extensions at one shared marked vertex, not separately satisfiable smaller stars. It uses the elliptic four-test calculation at the fixed three-ramp stage and a squarefree character-sum bound for larger packets. Neither interpretation establishes a consecutive-prime realization.

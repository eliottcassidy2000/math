# Small prime factors rule out three-unit odd first failures at every depth

This upgrades the [nested-period argument of Parmenides and Ramanujan](https://github.com/eliottcassidy2000/abstract-structures/blob/bc657908bcde03da5fe306b195468e11b6bf36f3/abstract-concepts/gilbreath-odd-first-failure-three-unit-loss-local-period.md) to a finite-prefix certificate valid at **all** wall depths for a class of origin heights. It extends [the height-six Lucas exclusion](https://github.com/eliottcassidy2000/math/blob/8f13c48affb58206fa9324817366eefd76a6fb91/research/hardy_gilbreath_height_six_cannot_supply_odd_first_failure_20261214.md).

**Theorem.** A first hot wall cell at odd height H≥3 cannot come from origin G=H+3 if G−1 has a prime factor q≤524,289. Also, without any restriction on G−1, such a route cannot begin with a toll of 2. This does not exclude later hot cells if an earlier failure has already occurred, or even heights.

## Small period from actual prime gaps

Let n be the first failure, and s the last preceding black depth. The rightmost row-s cell that carries the origin has height H+1, and its support is exactly the last s+1 top gaps. It pays 1 at that row and nothing after. There are only two units to pay before s.

- A first payment of 2 enters the even height H+1 in row one, after which all tolls before s are zero. The full row-one slice under that terminal parent is divisible by H+1, so the terminal top parities are constant. Use the dyadic shift L=4 below (already works without q).
- A first payment of 1 enters height G−1. Until the next unit at row r the route pays zero. The row-one slice of its height-(G−1) parent is divisible by G−1, and the initial raw adjacent gaps G and 1 fix their common residue as 1 modulo q. Thus the r+1 raw gaps of that cone all give prime steps 2 modulo q. There are at most 2q−1 consecutive prime positions in such a progression: 2q positions would contain two multiples of q even if one were q itself. The cone has r+2 prime positions, so r+1≤2q−2. At row r+1 the route is at even height H+1. All subsequent tolls before s vanish, so the top parity on the terminal collar has binary Pascal degree ≤r. Use the least power of two L≥2q−2.

The gcd statements are the signed-difference row identity; the terminal strip is the first-failure collar. These inputs use actual consecutive primes, but no distribution theorem in short intervals.

## Kill the period without estimating its repetition length

Let B be the anchored degree-s binary Pascal polynomial determined by the parity wall through n−1. Let Q be the degree-<L extension of the actual terminal parity collar (for the first-payment-2 case it is constant). It is globally L-periodic by Δ^L=1+S^L over F₂. On the s+1 positions ending at n, B and Q agree except for the last bit, since the first failure is odd. If s<L, then Δ^L B is zero. Otherwise their difference is the translated single binomial column C(i−(n−s),s) mod 2, identified by its s zeros and one 1. Therefore
```
 Δ^L B(i) = C(i−(n−s),s−L) mod 2.
```
Neither a zero tape nor a single translated Lucas column can contain both 11 and 101: an odd degree has nonadjacent ones, an even positive degree is constant on adjacent pairs after choosing its phase, and degree zero is constant.

For every dyadic L=4,...,2^20, the actual b_i XOR b_(i+L) contains *both* patterns in its first 57 positions, as verified below. This gives an explicit forbidden prefix once n is at least the listed d, the number of top gaps read. No asymptotic step is needed. For n<d, direct differencing clears all depths below 34, which covers L=4,8. For L≥16, the largest half-gap among the first d gaps is at most L/4+1 in every replay case. By minimality of L in the first-payment-1 case, q>L/4+1, and G≥q+1, so no origin this tall occurs before d. Thus the certificate covers early and late depths alike. The largest shift needs top primes only through 16,290,367. The theorem is a factor condition on G−1, not a bound on G itself.

```js
const maxk=20,R=256,LIM=17000000,N=(1<<maxk)+R;
const c=new Uint8Array(LIM), p=[3];
for(let q=3;q*q<LIM;q+=2)if(!c[q])for(let j=q*q;j<LIM;j+=2*q)c[j]=1;
for(let q=5;q<LIM&&p.length<=N;q+=2)if(!c[q])p.push(q);
if(p.length!==N+1)throw Error("sieve");
const b=Uint8Array.from(p.slice(1),(q,i)=>((q-p[i])/2)&1);
const rows=[];
for(let k=2;k<=maxk;k++){
 const L=2**k, w=Array.from(b.slice(L,L+R),(x,i)=>x^b[i]).join("");
 const j=w.indexOf("11"),z=w.indexOf("101");
 if(j<0||z<0)throw Error([k,j,z]);
 const d=L+Math.max(j+2,z+3);
 let M=0;for(let i=0;i<d;i++)M=Math.max(M,(p[i+1]-p[i])/2);
 if(k>=4&&M>L/4+1)throw Error([k,d,M]);
 rows.push([k,j,z,d,p[d],M]);
}
let v=Array.from({length:34},(_,i)=>(p[i+1]-p[i])/2);
while(v.length){if(v[0]>1)throw Error('early wall');v=v.slice(1).map((q,i)=>Math.abs(q-v[i]));}
console.log(rows);
```

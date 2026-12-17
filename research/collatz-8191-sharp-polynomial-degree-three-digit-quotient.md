# The three Pell digits have sharp polynomial degrees 117 and 156

Start with the [degree-39 five-phase trace](https://github.com/eliottcassidy2000/math/blob/4aef11b07aacbfd501bdae7dea0262516723f953/research/collatz-twenty-odd-8191-unsigned-five-phase-sharp-degree39.md) for the four marked rays of the genuine 29-step Collatz repair. The input here is the unsigned seed residue in F_8191, restricted to the exact 195-element orbit. Polynomials are only required to give the stated output on that orbit.

- The least degree of a polynomial **constant on each of the three digit classes with three distinct outputs** is **117**.
- The least degree for **any nonconstant Boolean output constant on each digit class** is **156**. This includes each equality test and its complement.
- Returning the **actual value c/5 mod 25**, regarded as one of the field elements 4, 9, 19, also takes degree **156**.

These are algebraic compression bounds; they do not bound arbitrary lookups, a sequence of character queries, or the number of arithmetic operations used by a circuit.

## Why lookup interpolation preserves the true minimum

Let T(n)=P_39(2X)² be the cited degree-39 polynomial in n (via the invertible affine expression for X²). Its five distinct values and targets are
```
T     1300  5472  5343  3794  7682
digit    4     4     9     9    19
```
Every function constant on the five trace fibers is H(T) on the orbit for a unique H of degree at most four. This composite has degree at most 156, below the 195 distinct input residues. If another polynomial of degree below 195 agrees there, their difference has 195 roots and degree below 195, hence vanishes identically. In particular, the minimum degree is exactly 39 deg H for nonconstant functions. The point count is needed; simply looking at Fourier modes below 39 would not control all putative degrees from 39 to 156.

To merge the two pairs, a quadratic bT²+aT+c must satisfy a+b(1300+5472)=a+b(5343+3794)=0. The two sums are 6772 and 946 mod 8191, distinct, so only a constant quadratic can merge both. The cubic T³+973T²+1645T takes values 4615, 93, 645 on the respective digit classes, proving the sharp 117.

For the three digit-indicator lookups, the leading quartic coefficients by Lagrange interpolation are 458, 7983, and 7941. All are nonzero, proving the Boolean statement because each nonconstant Boolean function on three labels is an indicator or a complement. For the actual digit value the weighted sum of those coefficients is 3401 mod 8191, also nonzero.

Archive parallels: [Artin trace fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/biased-boolean-compression-of-trace-fibers.md) distinguish the output quotient from the cost of a Boolean compression; [Moore holonomy subquotients](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/branch-holonomy-trace-modular-subquotient.md) motivate tracking which scalar polynomial survives reduction; [frieze fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/constant-cardinality-frieze-fibers-shrinking-precision-images.md) warn that a count is not a transition rule. Here we use both the actual trace polynomial and the five-point lookup, not just their cardinalities.

```js
const p=8191,M=x=>(x%p+p)%p,V=[1300,5472,5343,3794,7682],D=[4,4,9,9,19];
const inv=x=>{for(let i=1;i<p;i++)if(M(x*i)===1)return i;throw Error("unit");};
const F=x=>M(x*M(x*x)+973*M(x*x)+1645*x);
const L=V.map(x=>inv(V.reduce((a,y)=>x===y?a:M(a*(x-y)),1)));
const C=[4,9,19].map(d=>M(L.reduce((a,b,i)=>a+(D[i]===d?b:0),0)));
if(V.map(F).join()!=="4615,4615,93,93,645"||M(V[0]+V[1])===M(V[2]+V[3])||
   C.join()!=="458,7983,7941"||M(C[0]*4+C[1]*9+C[2]*19)!==3401)throw Error("degree");
```

# Exact autonomous Rule 90 clocks for 27 and 81

Start with the [marked-register atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/2430e8d915adfb9c5af918bc0c322303adcd490c) and [Hadamard's exact period-nine proof](https://github.com/eliottcassidy2000/math/commit/0d7d7718078b0f9dd50a3f50e0ef64c700236609). These are *time periods of a particular state*, not ring sizes where an observer can extract a factor clock from a longer orbit.

## General reduction

Let k≥2, m=3^(k−1), and λ be a primitive 3^k-th root in characteristic two. The order of 2 modulo 3^k is 2m, by v_3(4^(3^r)−1)=r+1 and parity, so λ has degree 2m. The roots z of z+z^(-1)=λ lie in that *same* field. Indeed the equation becomes u²+u=λ^(-2) on putting z=λu, and the trace of λ^(-2) to F2 equals the trace of λ: exponent multiplication by −2 permutes the primitive roots. That trace is zero for k≥2, as is also the coefficient of degree 2m−1 in Y^(2m)+Y^m+1. The map u→u²+u has image exactly the trace-zero subspace (kernel size two and trace of every image zero), proving the claim. Since λ is obtained from z, the spatial root z itself has degree exactly 2m. Its odd order divides 2^(2m)−1.

Let P_k=x^(2m) Φ_(3^k)(x+x^(-1)). It has degree 4m and no repeated roots: f'=1+x^(-2) vanishes only at x=1 where f=0. All roots are genuine spatial candidates. If the spatial odd part is h, an exact 3^k time clock exists iff h is divisible by the order of some root of P_k. Necessity uses the fact that an lcm of proper divisors of 3^k is still proper. It is not enough that the ambient impulse has period divisible by 3^k.

More generally, exact time period 2^a3^k exists iff the previous divisibility holds and the spatial size is divisible by 2^a. In the corresponding irreducible primary component, f^(3^k)−1 has local valuation one by the nonvanishing derivative and odd exponent. The factor multiplicity is the largest power of two dividing the spatial ring size. Take a nonzero vector of effective thickness one for a=0, or thickness 2^(a−1)+1 for a>0: the least squaring exponent killing the nilpotent difference is exactly a.

## Exact new cases

| Exact odd time period | All roots of P_k have this spatial multiplicative order | Minimum ring size |
|---:|---:|---:|
| 9 | 63 | 63 |
| 27 | 87,381 | 87,381 |
| 81 | 2,573,485,501,354,569 | 2,573,485,501,354,569 |

At k=3 the order is (2^18−1)/3. At k=4 it is (2^54−1)/7. The following certificate tests containment and excludes every maximal proper divisor of the claimed order; it proves that all roots, not just one selected root, have that exact order.

```js
const deg=x=>x.toString(2).length-1;
function rem(x,p){while(x&&deg(x)>=deg(p))x^=p<<BigInt(deg(x)-deg(p));return x}
function gcd(a,b){while(b){const t=rem(a,b);a=b;b=t}return a}
function mul(a,b,p){let x=0n;while(b){if(b&1n)x^=a;a<<=1n;b>>=1n}return rem(x,p)}
function xp(n,p){let x=1n,a=2n;while(n){if(n&1n)x=mul(x,a,p);a=mul(a,a,p);n>>=1n}return x}
for(const [k,M,ps] of [[2,63n,[3n,7n]],[3,87381n,[3n,7n,19n,73n]],
 [4,2573485501354569n,[3n,19n,73n,87211n,262657n]]]){
 const m=3**(k-1);let P=1n<<BigInt(2*m);
 for(const e of [m,2*m])for(let j=e;;j=(j-1)&e){P^=1n<<BigInt(2*m+e-2*j);if(j===0)break}
 if(xp(M,P)!==1n)throw Error('containment');
 let R=M;
 for(const p of ps){
  if(R%p!==0n)throw Error('spurious factor');
  for(let d=2n;d*d<=p;d++)if(p%d===0n)throw Error('not prime');
  while(R%p===0n)R/=p;
  if(gcd(P,xp(M/p,P)^1n)!==1n)throw Error('proper order');
 }
 if(R!==1n)throw Error('incomplete factorization');
}
```

The spatial 3^k ladder and the exact temporal 3^k ladder are very different. A spatial 27-site rule can generate a time prime 73 as previously proved; an *exact* autonomous time-27 state costs 87,381 sites. This is not an obstruction to an external nine-state decoder or a Sierpiński cover, and no general closed form for minimal order is asserted.


## Stronger requirement: read every time word at one cell

For odd spatial n use Fourier decomposition over an algebraic closure: the cell at position zero reads the sum of the spatial-mode coefficients at time t, each multiplied by its eigenvalue to the t-th power. For a primitive temporal order r=3^j, one spatial Frobenius orbit z supplies all the temporal conjugates. The F2-valued read from that orbit is the absolute trace of bλ^t. If the field of z is larger than the field of λ, relative trace onto the smaller finite field is surjective, so one still obtains the whole temporal irreducible component. Different temporal orders can be programmed independently by using disjoint spatial components. Conversely, even on a spatial ring of even length an output cannot have an odd temporal eigenvalue absent from the spatial decomposition: a polynomial identity for the operator is also an identity for each scalar time word. Thus for the minimum n it suffices to take the odd lcm and the Fourier construction proves sufficiency there.

Order one comes from spatial roots of order three. Order three comes exactly from spatial roots of order five, from x²Φ_3(x+x^(-1))=Φ_5(x). For exact arbitrary time words of length 9, 27, 81 the minimum n is therefore respectively lcm(3,5,63)=315, lcm(3,5,63,87381)=436905, and lcm(3,5,63,87381,2573485501354569)=90071992547409915. This strengthens the comparison between a state that merely cycles with the given period and a marked cell that can display an arbitrary periodic trace.

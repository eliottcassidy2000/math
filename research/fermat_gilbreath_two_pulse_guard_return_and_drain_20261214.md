# Two-pulse Gilbreath guards: exact return and heat drainage

In the directed strip x_i(t+1)=|x_i(t)−x_(i−1)(t)|, prescribe a binary guard x_0(t)=1 at t=0 and t=L, zero elsewhere. Start the next j≥1 columns at zero, and the following column at integer height B≥2. Write P for the least power of two at least j and wt for binary Hamming weight.

**Theorem.** If P does not divide L, the last binary column delivers infinitely many pulses to the hot column, and every finite B eventually becomes binary. If P divides L, every binary column returns to zero permanently, but exactly
```
W = L / 2^wt(j−1)
```
pulses arrive at the hot column. This cools it precisely when W≥B−1. If not, its eventual height is B−W. When a finite packet cools the hot column, its final binary state is (B−W) mod 2, not necessarily zero.

This complements the [constant-one guard bound](https://github.com/eliottcassidy2000/abstract-structures/commit/6f11f23decd7fa2d22214185fe7856d37734c74c) and the [periodic splice screen](https://github.com/eliottcassidy2000/abstract-structures/blob/80670e2ea62e5095ae3a5831dad85fd3a4432b32/abstract-concepts/gilbreath-marked-prime-comparisons/five-column-periodic-wheel-screen.md): returning the binary guard state to zero and transporting heat away are separate tests.

## Proof

The first j columns stay binary. The generating series in the j-th column over F₂ is
```
Y(z) = z^j (1+z^L)/(1+z)^j.
```
Indeed, the rule on binary states is XOR, and each initially zero column multiplies its driver's series by z/(1+z). Put R=2^v₂(L), L=Rm with m odd. In characteristic two,
```
1+z^L = (1+z)^R (1+z^R+...+z^((m−1)R)).
```
The second factor is nonzero at z=1. Thus Y is a polynomial exactly when R≥j, equivalent to P|L. All previous columns then eventually vanish too, since XOR-differentiating a zero tail gives the upstream zero tail. When R<j the last series is not a polynomial, so it has infinitely many ones.

For R≥j, the polynomial Y is the sum of m translates of (1+z)^(R−j); translations have spacing R, larger than its degree. There is no cancellation between translates. Expanding by binary bits gives weight 2^wt(R−j) for each copy. Since R is dyadic, R−j is the bitwise complement of j−1 in log₂ R bits, so the total is mR/2^wt(j−1). Each delivered 1 decreases a hot level by exactly one while that level is at least 2. At 0 or 1 it toggles parity.

Example: with j=8, pulses eight updates apart deliver one pulse and leave no binary tail, while pulses seven updates apart leave infinitely many downstream pulses. Thus the closely spaced input can cool any finite hot level while the farther-spaced input may fail.

## Replay

The symbolic proof applies to all j,L. This checks 4,096 parameter pairs and independently simulates the binary strip. It does not assert that a prescribed guard is supplied by the sequence of primes.

```js
function pw(j){let p=1;while(p<j)p*=2;return p;}
function pop(x){let c=0;for(;x;x&=x-1)c++;return c;}
let cases=0;
for(let j=1;j<=32;j++)for(let ell=1;ell<=128;ell++){
 const p=pw(j), q=2**pop(j-1);
 const x=new Uint8Array(j+1);let finite=true, count=0;
 for(let t=0;t<=ell+4*p;t++){
  x[0]=+(t===0||t===ell);
  count+=x[j];
  if(t>ell+2*p&&x[j])finite=false;
  for(let k=j;k>=1;k--)x[k]^=x[k-1];
 }
 if(finite!==(ell%p===0)||finite&&count!==ell/q)throw Error([j,ell,p,q,finite,count]);
 cases++;
}
console.log(cases);
```

# The next inverse Rule 90 clock: exact time 243

[Shannon’s reduction for time 27 and 81](https://github.com/eliottcassidy2000/math/commit/8975bb5f1e82ced886e6afcbd8ac72d4e2a499c1) and the [marked Rule 90 atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/abstract-concepts) separate the temporal orbit from the capacity of a named cell. Continue the inverse reduction one scale up.

**Exact autonomous state:** the least ring length supporting time period 243 under unshifted binary Rule 90 is
`M = 2^162−1 = 5846006549323611672814739330865132078623730171903`.
At this level every spatial eigenroot producing primitive time order 243 is primitive in the **full** ambient multiplicative group. The smaller ratios 1/3 at time 27 and 1/7 at time 81 do not persist.

**Universal one-cell output:** the least ring length on which one cell can display every binary word of period dividing 243 is `5M = 29230032746618058364073696654325660393118650859515`.

If λ has primitive order 243 in characteristic two, it has degree 162 and zero absolute trace. In the equation z+z^(-1)=λ, put z=λu: u²+u=λ^(-2) has a solution in the same field, since the trace of λ^(-2) is zero. All these roots are contained in the squarefree degree-324 polynomial
```
P=x^162*((x+x^(-1))^162+(x+x^(-1))^81+1).
```
Since every primitive λ is a Frobenius conjugate of every other, the spatial inverse pairs form two orbits exchanged by inversion (no nontrivial Frobenius power fixing λ can swap them). Their orders agree. The replay factors M and tests every maximal possible proper divisor: gcd(P,x^(M/p)−1)=1 for each prime p|M, so all P roots have order M. For an even spatial length the odd spectrum belongs to its odd part; a time period 243 needs a primitive 243 mode, not just lower orders. Length M therefore suffices and is necessary.

At every lower ternary order 3^j with 2≤j<5, the field of the inverse spatial roots is a subfield of F_(2^162). Thus all lower spatial orders already divide M. Order one is available at spatial order three. Primitive temporal order three instead needs spatial order five, which is absent from M because 162≡2 (mod 4). Shannon's Fourier trace argument then gives exactly 5M: each distinct temporal irreducible component can be programmed independently. This final argument applies at any level ≥2 at which the top inverse roots are primitive in the full ambient multiplicative group. There is no claim that all later levels have this property or that a large autonomous ring is required for a separate arithmetic certificate.

## Exact standalone replay

```js
const deg=x=>x.toString(2).length-1;
function rem(x,p){while(x&&deg(x)>=deg(p))x^=p<<BigInt(deg(x)-deg(p));return x}
function gcd(a,b){while(b){const t=rem(a,b);a=b;b=t}return a}
function mul(a,b,p){let x=0n;while(b){if(b&1n)x^=a;a<<=1n;b>>=1n}return rem(x,p)}
function xp(n,p){let x=1n,a=2n;while(n){if(n&1n)x=mul(x,a,p);a=mul(a,a,p);n>>=1n}return x}
const k=5,m=3**(k-1);
let P=1n<<BigInt(2*m);
for(const e of [m,2*m])for(let j=e;;j=(j-1)&e){P^=1n<<BigInt(2*m+e-2*j);if(j===0)break}
const M=(1n<<BigInt(2*m))-1n;
const ps=[3n,7n,19n,73n,163n,2593n,71119n,87211n,135433n,262657n,97685839n,272010961n];
if(xp(M,P)!==1n) throw Error("containment");
let R=M;const factor=[];
for(const p of ps){
 if(R%p!==0n)throw Error("not a factor");
 for(let d=2n;d*d<=p;d++)if(p%d===0n)throw Error("composite");
 let e=0;while(R%p===0n){R/=p;e++}factor.push([String(p),e]);
 if(gcd(P,xp(M/p,P)^1n)!==1n)throw Error("proper order "+p);
}
if(R!==1n)throw Error("incomplete");
for(const q of [3n,63n,87381n,2573485501354569n])if(M%q!==0n)throw Error("unexpected lower clock");
if(M%5n===0n)throw Error("order-three mode already present");
console.log(String(M),String(5n*M),factor);
```

# Three is the only odd prime that permanently divides either nested wrapper clock

Let H_t be the full Hamilton-path count after t cyclic wrappers a→T→b→a, starting from either a singleton or a transitive triple. For **every prime p≥5 and every t≥0**, some one of H_t,…,H_(t+(p−3)/2) is nonzero modulo p. In contrast, p=3 divides every H_t with t≥1 in either family. Thus the permanent prime divisor of these two count clocks is unique, despite the richer local behavior at varying primes. The bound does not assert any H_t is prime.

### Two cyclic tests and a tridiagonal trace

Put d=(p−1)/2. On odd functions over F_p use coordinates f(1),…,f(d). The [ordered-cover update](https://github.com/eliottcassidy2000/math/blob/37c00fc719d0d4eb12cd15b468c2d913f88102e5/research/gauss-chan-pak-odd-nested-all-dyadic-residues.md) acts as a tridiagonal matrix B: row i has diagonal i², subdiagonal −i, superdiagonal i, with missing entries omitted and last diagonal d²−d because f(d+1)=−f(d). Every interior superdiagonal is nonzero. Consequently the d linear forms f↦(B^j f)(1), j=0,…,d−1, are unit-triangular up to nonzero diagonal factors: j steps reach at most coordinate j+1, and the unique route to that coordinate has coefficient 1·2···j. A block of d zero observations therefore means the whole current state is zero.

The vector x is cyclic for B. Applying B to an odd monomial of degree n adds the monic degree-(n+2) term, with all other terms of degree at most n. Thus x,Bx,…,B^(d−1)x span the odd polynomials of degree ≤p−2, which evaluate injectively on F_p. If any B^t x vanished then B would be nilpotent on the whole space. For p≥5,
```
tr B = Σ_(i=1)^d i²−d = 1/2 mod p,
```
so nilpotence is impossible.

For the triple, x³=(B−2I)x. If some B^t x³ vanished, cyclicity of x would force B^t(B−2I)=0. Then every eigenvalue is 0 or 2 over an algebraic closure and tr(B²)=2 tr(B). For p>5, summing fourth powers over the half-field gives zero, and
```
tr(B²) = Σ i⁴ −2d³+d² −2 Σ_(i=1)^(d−1) i(i+1) = 1/4 mod p.
```
This is not 2 tr(B)=1. At p=5 the trace is 3 and the dimension is two, while eigenvalues 0 or 2 would give trace 0,2 or4, again impossible. Thus the triple state never vanishes either. Applying the d-observation test at every depth proves the bound.

At p=3 there is only one coordinate and B=0 on odd functions, explaining why [odd cores wrapped once](https://github.com/eliottcassidy2000/math/blob/e4220efa269b6f063373511d3003a37aadf7ee97/research/chan-pak-cyclic-outer-wrapper-divisible-three.md) cannot escape the factor of three. In that case *all* cover evaluations vanish mod 3, as used in the [outer shell obstruction](https://github.com/eliottcassidy2000/math/blob/9968f19fb3b5299deaf7d8110228d36440c09493/research/cauchy-chan-pak-universal-sevenfold-shells-through-eight.md). The prime-by-prime nonvanishing for p≥5 does not guarantee a single depth that avoids all of them simultaneously, nor prescribed Chan–Pak coverage.

### Finite check
```js
console.log((function(){function mod(x,p){return ((x%p)+p)%p;}
function scan(p){const d=(p-1)>>1,trace=Array.from({length:d},(_,k)=>{const x=k+1;return x*x-(x===d?x:0);});const tr=mod(trace.reduce((a,x)=>a+x,0),p),tr2=mod(trace.reduce((a,x)=>a+x*x,0)-2*Array.from({length:d-1},(_,k)=>(k+1)*(k+2)).reduce((a,x)=>a+x,0),p);let h=Array.from({length:d},(_,k)=>k+1),c=h.map(x=>mod(x*x*x,p));
function B(u){return u.map((z,k)=>{const x=k+1;return mod(x*(x*z+(k===d-1?-z:u[k+1])-(k===0?0:u[k-1])),p);});}
for(let j=0;j<d;j++){h=B(h);c=B(c);}return {p,tr,tr2,h:h.some(Boolean),c:c.some(Boolean)};}
return [3,5,7,11,13,17,19,23,29,31,151].map(scan);})());
```

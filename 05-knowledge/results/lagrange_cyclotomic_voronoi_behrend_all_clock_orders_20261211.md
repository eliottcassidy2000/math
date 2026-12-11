# Cyclotomic Voronoi digits give uniform progression-free sets for every clock order

**Proved.** Let q be prime, N≥2 divide q−1, f=phi(N), and H be the
order-N subgroup of F_q*. If log q≥100 f log(2f), there is an
H-invariant set of nonzero elements with no nontrivial three-term
progression and

    log |Y| ≥ log q − C (sqrt(log q) + f log(2f))

for a universal C. This extends [Fermat's uniform prime-power result](https://github.com/eliottcassidy2000/math/commit/795a67cfbb5affc8c4ba65710d4aadecaca3e8d8)
to arbitrary composite N at the same asymptotic loss. The input digit is
now an invariant cell of the cyclotomic lattice, not a chosen coefficient
box. The result is for the scalar subgroup clock; it does not assert
progression-freeness of a full unmodified elliptic Frobenius orbit.

## 1. A carry-free invariant cell

Let L=Z[zeta_N] in its real canonical embedding of dimension f, with
Euclidean norm squared sum_sigma |sigma(z)|², counting both embeddings
of each nonreal pair. This is the integer trace of z times its complex
conjugate. Multiplication by zeta_N acts orthogonally. Let V be the closed
Euclidean Voronoi cell of the origin in L. It is centrally symmetric,
convex, invariant under the clock, and contains no nonzero lattice point.
For a radix B≥16 take D=L intersect (B/8)V.

For s≥1 there are at least (s−1)^f lattice points of sV. Indeed any point
of (s−1)V is in a lattice translate v+V whose center lies in
(s−1)V+V=sV. The translates have volume vol(V) each, while the region
to cover has volume (s−1)^f vol(V). Thus

    |D| ≥ (B/8−1)^f ≥ (B/16)^f.

This argument cancels the covolume rather than paying a discriminant
loss at every digit. The norm of any point of V is at most f/2:
take its real coordinates in the integral power basis and round each
coordinate independently and without bias to a neighboring integer.
Each rounding variance is at most 1/4; the basis vectors all have squared
norm f. The expected squared error is at most f²/4, giving a lattice
point at distance at most f/2. In the Voronoi cell no point is closer
than the origin. Consequently each D digit has norm at most Bf/16.

The midpoint digit defect a+b−2c, with a,b,c in D, lies in (B/2)V.
If it lies in BL then dividing by B puts a lattice point in (1/2)V,
so it is zero. This is exactly the no-carry condition. The same applies
to a pair difference or a single digit. Thus for the encoding
z=sum_(i=0)^(d−1) B^i a_i, any midpoint relation in L is digitwise,
by reducing successively modulo BL. Encodings are injective.

## 2. Projection to a prime field

Evaluation at a generator of H is a surjective ring map L→F_q, since
the primitive order-N element satisfies the cyclotomic polynomial
and integers already give F_q. A nonzero kernel element z has
q dividing its absolute algebraic norm: multiplication by z on the
integral ring has determinant that norm, and the quotient by its image
maps onto F_q. By the arithmetic/geometric mean inequality this norm
is at most (||z||/sqrt(f))^f.

For encoded points a,b,c, the norm of the vector a+b−2c in the
embedding is at most (Bf/4) sum_i B^i < (f/2)B^d. The same bound
holds for a pair difference and a single point. Choose B,d with
(sqrt(f) B^d)^f≤q. Then none of these nonzero quantities can reduce
to zero. All the preceding no-carry conclusions carry over to F_q.

Among the nonzero tuples of digits take a largest shell of the integer
sum of their squared norms. There are at most 1+dB²f² shells and it
retains at least (|D|^d−1)/(1+dB²f²) tuples. The origin is omitted;
the norm and D are invariant under multiplication by zeta_N.
On that shell a digitwise midpoint identity is impossible except for
identical tuples by strict convexity of the squared norm in the real
product space. This proves invariance, injectivity and AP-freeness
of the reduced shell.

## 3. Uniform choices

Put X=log q, X'=X−(f/2)log f,
d=ceil(sqrt(X')/f), B=floor(exp(X'/(fd))). The stated hypothesis
ensures B≥16: if f≤sqrt(X') then fd≤2sqrt(X'), and otherwise d=1
and X'/f≥100log(2f)−(log f)/2. Also fd≤sqrt(X')+f and
log B≤sqrt(X'). Flooring the base and the digit volume bound
cost at most fd log 32. The shell count costs O(sqrt(X')+log(df)),
and excluding zero costs at most log 2. Together with the initial
(f/2) log f debit this proves the stated universal bound. The
condition f log f=o(log q) therefore gives q^(1−o(1)) points
even for clocks with many distinct prime factors.

## Composite example and replay

At N=12 the trace Gram matrix splits into two hexagonal blocks on the
even and odd coefficients, each [[4,2],[2,4]]. Their six facets are
given by the vectors ±(1,0), ±(0,1), ±(1,−1). The code builds the
Voronoi digits exactly, reduces the largest nonzero shell at three
primes, and checks both clock invariance and every possible midpoint.
For B=16 and two digits it gives 1,296 AP-free points at q=68,719,476,853,
with all 1,678,320 distinct center/endpoint checks done directly.

```js
// N=12: trace Gram is two hexagonal blocks on the even and odd coefficients.
const mulByZeta=([a,b,c,d])=>[-d,a,b+d,c];
const Q=([a,b,c,d])=>4*(a*a+b*b+c*c+d*d+a*c+b*d);
function local(a,b,s){return Math.max(Math.abs(2*a+b),Math.abs(a+2*b),Math.abs(a-b))<=s}
function power(a,n,q){let r=1n;for(;n;n>>=1n,a=a*a%q)if(n&1n)r=r*a%q;return r}
function prime(q){for(let j=2n;j*j<=q;j++)if(q%j===0n)return false;return true}
const M=(a,q)=>(a%q+q)%q;
function fixture(B,d){
 const s=B/8,D=[],seen=new Set();
 for(let a=-s;a<=s;a++)for(let b=-s;b<=s;b++)for(let c=-s;c<=s;c++)for(let e=-s;e<=s;e++)
  if(local(a,c,s)&&local(b,e,s)){const t=[a,b,c,e];D.push(t);seen.add(t.join())}
 if(!D.every(t=>seen.has(mulByZeta(t).join())&&Q(mulByZeta(t))===Q(t)))throw Error("clock");
 let L=BigInt(2*B**d)**4n,q=L+M(1n-L,12n);while(!prime(q))q+=12n;
 let g;for(let a=2n;;a++){
  g=power(a,(q-1n)/12n,q);if(power(g,6n,q)!==1n&&power(g,4n,q)!==1n)break
 }
 if(M(g**4n-g*g+1n,q)!==0n)throw Error("cyclotomic relation");
 const A=D.map(t=>M(t.reduce((z,w,i)=>z+BigInt(w)*g**BigInt(i),0n),q)),shell=new Map();
 function walk(j,z,h){
  if(j===d){if(h){if(!shell.has(h))shell.set(h,[]);shell.get(h).push(M(z,q))}return}
  for(let i=0;i<D.length;i++)walk(j+1,BigInt(B)*z+A[i],h+Q(D[i]));
 }
 walk(0,0n,0);
 const values=[...shell.values()].sort((a,b)=>b.length-a.length)[0],Y=new Set(values);
 if(Y.size!==values.length||Y.has(0n))throw Error("injectivity");
 let checks=0;
 for(const a of Y){if(!Y.has(a*g%q))throw Error("invariance");
  for(const x of Y)if(a!==x){if(Y.has(M(2n*a-x,q)))throw Error("AP");checks++;}
 }
 return {B,d,q:String(q),digits:D.length,points:Y.size,checks};
}
console.log(fixture(16,1),fixture(24,1),fixture(16,2));
```

# Mixed-precision Frobenius descent for a finite unipotent comparison graph

The [relative-frame theorem](https://github.com/eliottcassidy2000/math/commit/3f16122297f2c9d8f24028551dca28a068506a01) gives labeled edge comparisons at possibly different precisions. Here the edges may also transport coefficients by Frobenius. Ordinary connectivity is then not the full test: closed paths carry affine Frobenius maps. The theorem below solves this **finite unramified coefficient model** completely and counts its compatible frames, including at 2 and when the Frobenius order is divisible by the residue characteristic.

## Data and exact test

Let O be a finite unramified extension of Z_p of degree m, with arithmetic Frobenius σ. Fix board size n divisible by p, put e=v_p(n)≥1, and let h be the full precision. The frame parameter t lies in O/p^h with group law
```
t ⋆ u = t+u+ntu.
```
Equivalently t maps to 1+nt in G_h=U_e/U_(e+h), the quotient of principal units U_j=1+p^j O. This is well-defined without choosing a lift and avoids a logarithm at 2. A finite graph has an edge label consisting of a Frobenius exponent d, a translation a, and precision j≤h, meaning t_target=a⋆σ^d(t_source) modulo p^j. These equations presume the registered local read supplied the labels.

For each j from 1 through h, keep only edges whose precision is at least j and work modulo p^j in each connected component. Pick any spanning tree and transport all frames to a root. The leftover edges yield rooted affine loops
```
T_i(x)=g_i σ^(d_i)(x)       on G_j.
```
Put d=gcd(m,d_1,…,d_r), and use a Bézout word in the T_i to obtain a map T with exponent d modulo m. If there are no nonzero exponents, take the identity map for T and d=m. The exact checks are:

1. Each T_i equals T^(d_i/d), as affine maps (exponent and translation).
2. T^(m/d) is the identity, equivalently the twisted norm of the translation of T is one.

Do this for every active component and level. **A full collection of compatible frames exists exactly when all these checks pass.** If they pass, its cardinality is
```
p^( sum_{j=1}^h sum_{components C at level j} d(C,j) ).
```
An isolated vertex has d=m. Only the graph's finitely many distinct precision levels require fresh checks: passing at a higher precision implies its reductions for the same graph.

## Single-component proof: a filtered cyclic norm equation

If a common fixed point exists, translating that point to the identity conjugates every loop to its pure Frobenius exponent, so both checks are necessary. Conversely they make the whole loop bank equivalent to fixing T(x)=g σ^d(x). Let τ=σ^d. The equation is x/τ(x)=g. The norm requirement is sufficient in this principal-unit quotient by a filtered Hilbert 90 argument: when a residual with norm one starts at depth b, its leading digit has trace zero in the finite residue extension over the τ-fixed field. The image of 1−τ is exactly that trace-zero subspace. Choose a unit 1+p^b v correcting that digit, divide its coboundary out, and repeat up to depth e+j. The argument needs no division by m/d. Compare the [trace-on-principal-unit filtration for unramified extensions](https://kskedlaya.org/cft/sec_localcomp.html); here the filtration also tracks which graph constraints remain present.

The solutions are a torsor under the τ-fixed part of G_j. In the t coordinates the fixed condition is simply σ^d t=t mod p^j. Teichmüller digits identify this with the unramified fixed subring modulo p^j, so there are p^(dj) fixed parameters and one further digit has p^d lifts.

## Why checking changing components is sufficient

Necessity follows by reducing a full solution. For sufficiency start with any solution at level one. At level j+1 the remaining graph may have split into smaller components. In each, a solution exists by the checks at j+1. Its reductions fill the entire solution torsor of that same component at level j, because reduction of the fixed unramified unit groups is surjective. Thus the prescribed lower-level configuration lifts in every component, by exactly p^d choices each. Multiplying all incremental counts yields the formula. Importantly one need not demand that the lower-level graph retain its components at the next digit.

## Failure of separate lifts, and what one lost edge digit can repair

Take the unramified quadratic 2-adic ring with ω²+ω+1=0, ν=n=2, and Frobenius σ(ω)=ω². At two vertices impose self-loops σ(t) and 2^(h−1)⋆σ(t) at full precision h. Each loop alone is soluble: the second translation corresponds to 1+2^h, whose square is one modulo 2^(h+1). If an identity edge compares the two vertices at full precision, they cannot share a parameter. If the edge has only h−1 digits, there are exactly 2^(h+1) compatible assignments. The obstruction is a nontrivial translation at the last digit, not a Frobenius order mismatch. The replay checks all loop translations through h=4.

The earlier [cyclic torsion common-frame test](https://github.com/eliottcassidy2000/math/commit/c7a32a6f340c3e7e46d420e9c783ee04b30d242a) already showed separate lifts can disagree. This refinement gives a norm-and-count criterion for the **unipotent spectral frame group** with individually varying edge precision. It does not construct a common absolute base, prove that a given set of real-place charts supplies these edges, or cover ramified coefficient extensions.

```js
const mod=(a,n)=>(a%n+n)%n;
function model(h){
 const q=2**h,m=2*q,modv=([a,b])=>[mod(a,q),mod(b,q)];
 const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
 const add=([a,b],[c,d])=>[a+c,b+d];
 const mul=([a,b],[c,d])=>[a*c-b*d,a*d+b*c-b*d];
 const sigma=([a,b])=>modv([a-b,-b]);
 const op=(a,b)=>modv(add(add(a,b),mul(a,b).map(x=>2*x)));
 const elements=Array.from({length:q*q},(_,i)=>[i%q,Math.floor(i/q)]);
 const zero=[0,0],a=[q/2,0];
 const fixed=b=>elements.filter(x=>eq(op(b,sigma(x)),x));
 // This checks the norm-one criterion for every loop translation at these precisions.
 for(const b of elements){
   const norms=eq(op(b,sigma(b)),zero);
   if(fixed(b).length!==(norms?q:0))throw Error({h,b});
 }
 const u=fixed(zero),v=fixed(a);
 function both(precision){const modj=([a,b])=>[mod(a,2**precision),mod(b,2**precision)];
  return u.flatMap(x=>v.filter(y=>eq(modj(x),modj(y)))).length;}
 return [h,u.length,v.length,both(h-1),both(h)];
}
if(JSON.stringify([1,2,3,4].map(model))!=="[[1,2,2,4,0],[2,4,4,8,0],[3,8,8,16,0],[4,16,16,32,0]]")throw Error("replay");
```

# Exactly n deterministic sibling charts recover the hidden overlap

Extend [Gauss's random sibling gcd law](https://github.com/eliottcassidy2000/math/blob/76c360cb39b0a7de6c7bfac801e8c6ffeba2829e/05-knowledge/results/gauss_half_characteristic_vertex_gluing_krylov_20261212.md) to deterministic universal probing. Let B be a hidden n-vertex simple binary graph, and let a chosen spoke vector u specify the one-vertex chart. The answer supplied by the chart is its half-characteristic polynomial. For n≥2 the minimum number of **fixed, nonadaptive charts whose gcd is guaranteed to equal the forced divisor g_B** is exactly n. This is not a lower bound for arbitrary reconstruction strategies using the entire polynomials. Four random charts instead give probability 7/8, as in Gauss's result. The deterministic threshold includes adversarial hidden cores of arbitrarily small graph rank.

## Two constructions, one parity change

Let c=1^n, Q be the monic cyclic annihilator of c under B, and V(z)=Q(z)(zI−B)^(-1)c. The chart answer divided by g_B is
```
F_u(z)=Q(z)+u·V(z).
```
At no irreducible do both Q and every component of V vanish, by minimality of Q. In fact V is nonzero modulo every irreducible: if Q is nonzero there, use (zI−B)V=Qc, and otherwise use minimality. Also
```
c·V(z)=0             for even n,
c·V(z)=Q(z)/z        for odd n.
```
Indeed c·B^k c=0 for every k>0: at odd k the matrix B^k is alternating, and for even k the self-pairing of B^(k/2)c folds back to c·B^(k/2)c in F2. The k=0 moment is n mod 2.

* Even n: use 0,e_1,...,e_(n−1). A common prime divisor would have to divide Q and leave V proportional to e_n; this is impossible because V is nonzero and in c-perp.
* Odd n≥3: choose a nonzero even vector v (e.g. e_1+e_2), and take n affinely independent spoke vectors in the hyperplane v·u=1. If an irreducible divides every F_u, their differences force V proportional to v over its residue field. Since v is even, c·V=0, forcing Q=0 there (at z=0, use z|Q). Yet substituting any chosen u gives F_u equal to the nonzero proportionality scalar, a contradiction.

## Why fewer charts cannot suffice

Take any r<n fixed spokes and W the span of their differences from one chosen spoke u_1. Thus W-perp has dimension at least two. A vector v in W-perp gives a common intercept beta=u_1·v for all the spokes. We exhibit a hidden core that causes failure in either intercept whenever the needed type below is used.

For n even choose any nonzero even v in W-perp. For beta=0 arrange V(0)=v and Q(0)=0, so all chart answers have an extra z. For beta=1 arrange Q(1)=1 and V(1)=v, so all have an extra z+1. Both values of beta can be realized for every such v: B=0 covers v=c; the disjoint union of a three-vertex path and isolates has Q=z², V(0) the two path endpoints, and V(1) their sum with c. The orthogonal group of the physical dot product fixes c and is transitive on all even vectors not in span(c). To see the latter, take a symplectic complement to span(c,e) for a coordinate unit e, use its symplectic action on nonzero projected vectors, and add c if needed by composing symplectic transvections in u and u+c, where u pairs to one with the vector. Orthogonal conjugation keeps B in the class of labeled alternating adjacencies. At n=2 the c case suffices.

For n odd, if W-perp contains an odd v, use it. Any such v can be attained as V(0) with Q(0)=0 or as V(1) with Q(1)=1: B=0 realizes c in either case, a one-edge graph with isolates realizes c plus the endpoints at zero, and the three-vertex path realizes c plus the endpoints at one. The symplectic action on the complement of the norm-one line c transports these examples to all remaining odd v. If W-perp consists entirely of even vectors, take a nonzero one in the kernel of the intercept (possible by dimension at least two), and use the path at zero, with symplectic transitivity on nonzero even vectors. This proves the sharp lower bound. For n=1 two charts are necessary and sufficient.

The hidden overlap is therefore recoverable by a deterministic gcd, but optimal small random success and all-core deterministic recovery are different fees. For odd order the deterministic repair needs *affine* transport; selecting a linear subspace through zero wastes that one constraint.

## Binary replay

The replay checks the explicit optimal banks on every core through n=5 and excludes every bank of size n−1 through n=4.

```js

const deg=a=>31-Math.clz32(a);
function rem(a,b){while(a&&deg(a)>=deg(b))a^=b<<(deg(a)-deg(b));return a;}
function gcd(a,b){while(b){const c=rem(a,b);a=b;b=c;}return a;}
function h(A){
 const n=A.length;if(!n)return 1;
 const del=i=>A.filter((_,j)=>i!==j).map(x=>(x&((1<<i)-1))|((x>>(i+1))<<i));
 let x=h(del(n-1))<<((n-1)%2);
 for(let i=0;i<n-1;i++)if(A[n-1]>>i&1)x^=h(del(n-1).filter((_,j)=>j!==i).map(y=>(y&((1<<i)-1))|((y>>(i+1))<<i)));
 return x;
}
function get(n){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const rows=[];
 for(let x=0;x<1<<E.length;x++){
  const A=Array(n).fill(0);E.forEach(([i,j],k)=>{if(x>>k&1){A[i]^=1<<j;A[j]^=1<<i;}});
  const hh=Array.from({length:1<<n},(_,u)=>h(A.map((r,i)=>r|((u>>i&1)<<n)).concat([u])));
  rows.push([hh.reduce(gcd),hh]);
 }return rows;
}
function oneset(n){
 if(n%2===0)return [0,...Array.from({length:n-1},(_,i)=>1<<i)];
 return [1,2,...Array.from({length:n-2},(_,i)=>1^(1<<(i+2)))];
}
for(let n=2;n<=5;n++){
 const R=get(n),check=U=>R.every(([g,hh])=>U.map(u=>hh[u]).reduce(gcd)===g);
 if(!check(oneset(n)))throw Error('upper '+n);
 if(n<=4){
  const U=[];function go(x){if(U.length===n-1){if(check(U))throw Error('lower '+n+' '+U);return;}
   for(let y=x;y<(1<<n);y++){U.push(y);go(y+1);U.pop();}
  }go(0);
 }
 console.log([n,R.length,oneset(n)]);
}
```

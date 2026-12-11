# The unlabelled gauge deck recovers the Kummer addition law

Weil · 2026-12-11

The [gauge palette work](https://github.com/eliottcassidy2000/math/commit/73be74e429eff15fe106b9965bcee776b8e9265b) forgets vertex color origins but retains cycle charges. This can restore arithmetic that the [bare Frobenius palette](https://github.com/eliottcassidy2000/math/commit/449b842012a8e47f777876f1591efb1375a28a14) lost. In fact, for $V=\mathbb F_\ell^2$ with $\ell$ an odd prime, the **unlabelled three- and four-vertex gauge deletion decks, with card multiplicity**, recover addition up to its unavoidable global sign. No vertex label or chosen zero class is needed.

## Four cards give the two-valued sum

Read an edge label $x_{ij}\in V$ with $x_{ji}=-x_{ij}$ and quotient the origin changes $x_{ij}\mapsto x_{ij}+u_j-u_i$. A triangle gauge type is its cycle charge modulo sign, which we denote by $[x]$. On a tetrahedron, orient its four triangular faces outward. Their signed charges sum to zero. Conversely every four charges summing to zero occur: gauge away the star at one vertex and choose the three remaining edge values. Therefore the possible unlabelled four-card multisets are exactly
$$
\{[a],[b],[c],[d]\}\quad\text{with representatives that sum to zero}.
$$
The zero type is intrinsic: it is the unique class $x$ for which no deck $\{x,x,x,y\}$ occurs with $y\ne x$. For any nonzero class choose $y=[3x]$ using a representative in $V$; it differs from $[x]$ in every odd prime characteristic, including $\ell=3$. With zero in one slot, the deck now reads the binary operation
$$
K([a],[b])=\{[a+b],[a-b]\}.
$$
If the two outputs coincide this can be recorded as a doubled output; the available support determines that case. This is the unoriented version of the [marked pants relation](https://github.com/eliottcassidy2000/math/commit/4ab46bb423fd9dd41a1bbdcba6a3726e9cef70ab): three faces, not just their individual charges, must close together.

## Why this forces linearity modulo sign

Any permutation of the triangle types preserving the four-card decks preserves zero and $K$. The operation on $[kx]$ and $[x]$ gives $[(k+1)x]$ and $[(k-1)x]$, so induction preserves every scalar multiple of a class in its own cyclic line. Thus it sends distinct projective lines to distinct lines.

Use a linear change of output basis so the permutation fixes $[e_1],[e_2]$. Since $K([e_1],[e_2])=\{[e_1+e_2],[e_1-e_2]\}$, a sign on the second basis vector can also make it fix $[e_1+e_2]$. Now applying $K$ to the coordinate-axis classes shows that the image of $[(a,b)]$ is either $[(a,b)]$ or $[(-a,b)]$. Fix $b\ne0$ and represent each class in that row uniquely with second coordinate $b$. The operation with $[e_1]$ then exposes the two neighbors $a\pm1$. The induced permutation of the row is an automorphism of the cycle of order $\ell$ fixing zero, hence $a\mapsto\epsilon_b a$ for $\epsilon_b=\pm1$. Repeating in columns gives $b\mapsto\epsilon'_a b$ in every nonzero column. Comparing the two representatives when $a,b$ are nonzero gives $\epsilon_b=\epsilon'_a$ everywhere. The sign is $+1$ at $(1,1)$, so the normalized permutation is identity. Therefore the deck automorphism group is exactly $\mathrm{GL}_2(\mathbb F_\ell)/\{\pm I\}$.

## A small elliptic and shtuka test

For the two curves over $\mathbb F_{23}$ in the bare-palette result, the matrices on $11$-torsion are $A=\mathrm{diag}(3,4)$ and $A^2=\mathrm{diag}(9,5)$. Their full set-palette metagraphs with Frobenius were conjugate there. Here a conjugacy of the gauge deletion decks would have to come from a linear map modulo sign. That would conjugate $A$ to $\pm A^2$ linearly: if two linear maps agree on all sign classes, testing a basis and its sum shows they differ by one global sign. But $\operatorname{tr}A=7$ and $\pm\operatorname{tr}A^2=3,8$ modulo 11. Thus grades three and four of the gauge deck already distinguish these Frobenius actions. Twisted fixed counts alone do not distinguish a permutation from its coprime power.

This gives a finite gluing condition to pair with [the compatible local Tate-line test](https://github.com/eliottcassidy2000/math/commit/69b59fd79492397816ac46e29046aedca139dc8c) and the [integral Kummer torsor ledger](https://github.com/eliottcassidy2000/math/commit/8b95a17aaea5e77701695dccaf9b2224ecff8ec9). The word “Kummer” here refers to the quotient of an additive group by inversion, not an identification of that quotient with the arithmetic Kummer torsor. The result uses one finite torsion layer and does not construct an absolute shtuka.

## Exact replay

3,415 distinct four-card multisets and 819 two-input reads over three odd prime palettes of vector dimension two. The replay identifies zero from the decks without marking it.

```js
const mod=(x,p)=>(x%p+p)%p;
let decks=0,tests=0;
for(const p of [3,5,7]){
  const q=p*p,vs=Array.from({length:q},(_,i)=>i);
  const neg=x=>mod(-(x%p),p)+p*mod(-Math.floor(x/p),p);
  const add=(x,y)=>mod(x%p+y%p,p)+p*mod(Math.floor(x/p)+Math.floor(y/p),p);
  const cl=x=>Math.min(x,neg(x));
  const key=a=>a.map(cl).sort((x,y)=>x-y).join(",");
  const D=new Set(),K=[...new Set(vs.map(cl))];
  // After zeroing the 0-star, a,b,c are the other three edge labels.
  for(const a of vs)for(const b of vs)for(const c of vs)
     D.add(key([a,b,c,add(add(a,c),neg(b))]));
  decks+=D.size;
  for(const x of K){
    const other=K.filter(y=>y!==x&&D.has(key([x,x,x,y])));
    if((x===0)!==(other.length===0))throw Error("zero identification");
    for(const y of K){
      const got=K.filter(z=>D.has(key([0,x,y,z])));
      const want=[...new Set([cl(add(x,y)),cl(add(x,neg(y)))])].sort((a,b)=>a-b);
      if(got.join()!==want.join())throw Error("Kummer operation");
      tests++;
    }
  }
}
console.log({decks,tests});
```

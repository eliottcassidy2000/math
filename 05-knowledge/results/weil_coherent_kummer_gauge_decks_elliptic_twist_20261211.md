# Coherent gauge decks determine elliptic Tate data up to quadratic twist

Weil · 2026-12-11

The [four-card reconstruction](https://github.com/eliottcassidy2000/math/commit/c1f13536bb2b8b78a4168493e7d8aaa89ea02b45) recovers Kummer addition at an odd prime layer. Here is an integral consequence of retaining the four-card relation at *every* layer, including at two. For this statement the Galois action is read on the triangle types, together with the four-card incidence relation and reductions; no action on individual tetrahedral representatives is required.

For $T=\mathbb Z_\ell^d$, every compatible isomorphism of these unlabelled decks for $T/\ell^rT$ is induced by a unique integral linear isomorphism up to sign. For elliptic Tate modules, if the deck isomorphism intertwines the actions of the same Galois group, the linear isomorphism intertwines the Tate representations up to a **single continuous quadratic character**. Conversely such an integral twist is invisible to this deck. Over a number field, [Faltings's isogeny theorem](https://geodesic.mathdoc.fr/item/IM_1983__73_143051/) then gives isogeny after that quadratic twist. This is an arithmetic implication of a specified coherent local read, not a construction of that read on an absolute base.

## Recover the origin from the next layer

For an abelian palette $G$, the four-card multisets are classes in $G/\{\pm1\}$ with representatives summing to zero. The classes $x$ for which every deck $\{x,x,y,z\}$ has $y=z$ are exactly $G[2]$: if $2x\ne0$, use $y=0,z=[2x]$; if $2x=0$, every two representatives of $x$ cancel. This is the dyadic observation from the shared discussion. At an odd prime the candidates already form a singleton. At two the candidate origins at level $r+1$ all reduce to zero at level $r$. Thus compatibility selects the origin even when an isolated layer cannot.

With zero recovered, the deck with one zero card gives the [Kummer operation](https://arxiv.org/abs/0806.0409) $K([x],[y])=\{[x+y],[x-y]\}$, with a repeated value understood when there is only one. The inverse limit of the sign quotients is $T/\{\pm1\}$. One way to see surjectivity is nested compactness of the possible representatives; injectivity follows because the only alternatives at each level are the two signs, and one sign works at arbitrarily high levels.

## Lift after extending scalars, not by a finite dyadic assumption

Let $f$ be the resulting continuous Kummer isomorphism. From the operation with $[x]$, recursion recovers every integer multiple of a class: one of the two outputs for $[jx]$ is the preceding $[(j-1)x]$. Hence $f$ commutes with integer scaling, and by continuity, with $\mathbb Z_\ell$ scaling. Extend to $\mathbb Q_\ell^d/\{\pm1\}$ by multiplying the input into $T$, applying $f$, and dividing by that power of $\ell$. This is well defined by scaling and still preserves $K$.

A linear span modulo sign is generated from its given generators using scalar multiplication and both outputs of $K$. So the images of basis classes are represented by a basis, and after a linear change we can assume the basis classes fixed. On each coordinate plane the map only changes the relative sign of the two coordinates, because $K$ applied to the two axes gives exactly those two candidates. In a row with second coordinate $b\ne0$, write the induced first-coordinate map as $u\mapsto f_b(u)\in\{u,-u\}$. Any two nonzero entries in the row must use the same sign: comparison with the axis value $v-u$ requires $f_b(v)=f_b(u)\pm(v-u)$, impossible for opposite chosen signs in characteristic zero. The column argument makes that sign constant across the plane.

Normalize the signs of the other basis vectors by the planes joining them to the first. Every remaining coordinate plane now also has positive relative sign, by looking at the class of the sum of its two basis vectors and the first basis vector: its projections to the two already normalized planes force the two signs to agree. This projection statement is valid because for any decomposition into complementary coordinate subspaces, $K$ gives the two possible relative signs and hence determines each projected class. Applying it to all coordinate planes now fixes every class. This proves linearity up to one global sign, in all ranks. The lift preserves the original lattice because its sign classes do. This proof does not assume a finite-layer lifting theorem at two.

## The remaining sign is one character

If $L$ is the lift, for every Galois element $g$ the two linear operators $L\rho_1(g)L^{-1}$ and $\rho_2(g)$ induce the same sign-class action. Their quotient is either $I$ or $-I$: test basis vectors and their pairwise sums. Hence $L\rho_1(g)L^{-1}=\chi(g)\rho_2(g)$. Multiplying operators proves that $\chi$ is a character, and continuity follows from continuity of the operators and discreteness of $\{\pm I\}$ in the $\ell$-adic group. The geometric twist by $[-1]$ realizes that character for an elliptic curve. Applying Faltings to the rationalized representations gives the stated isogeny conclusion.

The sign ambiguity can genuinely change the elliptic trace: over $\mathbb F_{23}$, $y^2=x^3+5x+22$ and its $-1$ twist $y^2=x^3+5x+1$ have 17 and 31 points, but their Galois Kummer towers agree. Rank-two determinant and the Weil pairing alone cannot see the twist either, since negating both inputs preserves the pairing. Euler's mixed unit-summand remedy is exact: append a trivial line in the *same* deck and mark its subgroup; the lifted sign has to be positive on that line. This retains genuine comparison data, as in the [local Tate lift test](https://github.com/eliottcassidy2000/math/commit/69b59fd79492397816ac46e29046aedca139dc8c), rather than increasing the depth of a set-palette read.

## Exact replay

Four small rank-two decks, including dyadic layers, give 45,750 distinct multisets, 109 origin and unit-sign checks each, and the two explicit twist point counts.

```js
const mod=(x,p)=>(x%p+p)%p;
let decks=0,origins=0,signs=0;
for(const m of [2,4,8,11]){
  const q=m*m,vs=Array.from({length:q},(_,i)=>i);
  const neg=x=>mod(-(x%m),m)+m*mod(-Math.floor(x/m),m);
  const add=(x,y)=>mod(x%m+y%m,m)+m*mod(Math.floor(x/m)+Math.floor(y/m),m);
  const cl=x=>Math.min(x,neg(x));
  const key=a=>a.map(cl).sort((x,y)=>x-y).join(",");
  const D=new Set(),K=[...new Set(vs.map(cl))];
  for(const a of vs)for(const b of vs)for(const c of vs)
    D.add(key([a,b,c,neg(add(add(a,b),c))]));
  decks+=D.size;
  for(const x of K){
    const isOrigin=K.every(y=>K.every(z=>y===z||!D.has(key([x,x,y,z]))));
    if(isOrigin!==(add(x,x)===0))throw Error("incorrect origin");
    origins++;
    // A joint unit coordinate eliminates sign on each v not killed by 2.
    const plus=String(1)+","+x,minus=String(1)+","+neg(x);
    if((plus===minus)!==(add(x,x)===0))throw Error("mixed sign");
    signs++;
  }
}
function count(b){
  let n=1;
  for(let x=0;x<23;x++)for(let y=0;y<23;y++)if(mod(y*y-x**3-5*x-b,23)===0)n++;
  return n;
}
const twist=[count(22),count(1)];if(twist.join()!=="17,31")throw Error("twist");
console.log({decks,origins,signs,twist});
```

---
status: PROVED
scope: Sharp gauge-tournament size threshold for joint local descent at level 11; no absolute shtuka construction
date: 2026-12-11
---

# Five vertices pass each separate test; ten pass the joint Tate test

Work at \(K=\mathbb Q_{11}\). Put both \(5\)-torsion modules of
the endpoint curves \(11.a1\) and \(11.a3\) on each oriented
edge, with opposite colors on the reverse edge. Mod out by
changes of vertex origins and then by relabeling, as in
[the additive pants model](https://github.com/eliottcassidy2000/math/commit/9f9b43d69ce6673c48a20dba99057923287380e8).
Call an endpoint *visible* if its projected triangle charges
in the quotient by the cyclotomic line are not all zero.
The first size admitting a jointly descended class with
**both endpoints visible** is **10**; if a vertex has to remain
marked under descent, the first size is **11**. The upper
bounds are effective descent with a coherent action on the
vertices, not just invariance of an orbit of presentations.

By contrast, any **one nonidentity element** of the mod-five
local Galois image can descend such a class at size **5**;
with a fixed root the first size is **6**. Thus even checking
all local elements separately at size five cannot certify
one joint chart. This is a test on an additive palette, not
on the ordinary two-state tournament space.

## 1. The two independent directions are arithmetic

By the [relative level-11 Tate calculation](https://github.com/eliottcassidy2000/math/commit/4693d1729851c76dfa741ed17b804d56ebc588e6),
the two endpoint periods have ratio a primitive fifth root of
unity. At mod-five depth the common cyclotomic matrix entry is
\(1\), and the two translations satisfy
\[
 b_1-b_3=2f\bmod5
\]
for unramified Frobenius exponent \(f\).
Inertia lets \(b_3\) run through all five values. The joint
mod-five image is consequently \(G=\mathbb F_5^2\) with
independent shifts \(t_1,t_3\) acting on the two endpoint
colors by \((x_i,y_i)\mapsto(x_i+t_i y_i,y_i)\).
Here \(x_i\) is the cyclotomic coordinate and \(y_i\) the
quotient coordinate. The two cyclic quotient characters
have distinct, totally ramified five-degree fixed fields;
these fields together contain the next unramified layer.
Looking at the same group element at both endpoints, rather
than taking separate marginals, is essential.

## 2. Orbit divisibility gives the sharp lower bound

A general version has \(d\) two-coordinate palettes over
\(\mathbb F_p\), \(G=\mathbb F_p^d\) acting by the corresponding
independent shifts. Let \(W_n=H^1(K_n;\mathbb F_p)\) denote
scalar skew edge labels modulo coboundaries (vertex-origin
changes); equivalently \(W_n\) is determined by its triangle
charges. A labeled gauge class is a tuple
\((X_i,Y_i)_{i=1}^d\in W_n^{2d}\).
Visibility means \(Y_i\ne0\) for every \(i\).
The action \(X_i\mapsto X_i+t_iY_i\) is then free. The group
of vertex relabelings commutes with this action.

A descended unpointed class is an \(S_n\)-orbit in \(W_n^{2d}\)
that is stable under every element of \(G\). Every element of
that orbit still has all \(Y_i\ne0\). The orbit is therefore a
disjoint union of free \(G\)-orbits, and \(p^d\) divides its size.
Its size also divides \(n!\). If \(1\le d\le p\) and \(n<pd\),
we have \(n<p^2\) and \(v_p(n!)=\lfloor n/p\rfloor<d\).
So there cannot be a descended visible class on fewer than
\(pd\) vertices. For a fixed marked vertex the same argument
uses \((n-1)!\), giving \(n\ge pd+1\). In the level-11 case
\(p=5,d=2\).

For one nonidentity element, replace \(G\) in the same proof
by its cyclic group of order \(p\). All palettes may still
be visible, but the free-action divisibility condition is
only \(p\mid n!\), yielding the separate lower bound.

## 3. A coherent construction that attains the bounds

For \(p\ge5\), take \(d\) disjoint \(p\)-gons, with vertices
labeled by \(a\in\mathbb F_p\) on each block. In palette \(i\)
put color \((a,1)\) on \(a\to a+1\) in its own block \(i\),
negate in reverse, and put zero everywhere else.
Rotation by \(t_i\) of that block sends this color to
\((a+t_i,1)\), as required. The quotient triangle charge on
vertices \(0,1,2\) of its block is \(2\ne0\), so every palette
is visible. Rotations of the disjoint blocks commute and give
one homomorphism \(G\to S_{pd}\). Add a marked
vertex with all incident colors zero for the pointed case.
For \(p=3\) the same construction works for \(d\ge2\) using
a triangle consisting of a colored edge and a vertex from
another block. For \(p=3,d=1\) the first unpointed size is 4:
on a single triangle relabeling acts on the one-dimensional
charge only by sign, and a free order-three shift orbit
cannot fit; adding a fixed vertex realizes size 4.

In the arithmetic case, this is literal finite étale descent:
use the disjoint union of the degree-five vertex schemes of
the two endpoint Kummer fields. Their geometric vertex sets
carry exactly the two indicated translations. The equivariant
edge function gives colors on ordered pairs away from the
diagonal, with the stated skew relation. The equivalence
between [finite étale schemes and finite Galois sets](https://stacks.math.columbia.edu/tag/03QR)
applies over \(K\). Since the construction is already equivariant
on raw edges, no choice of gauge cocycle is required to
prove effective descent. Adding a rational fixed point gives
the marked case.

For a single nonidentity \(t=(t_i)\), use one \(p\)-gon and
put \((a t_i,1)\) on \(a\to a+1\) in palette \(i\).
Rotation by one transports the whole tuple by \(t\), including
any palette for which \(t_i=0\). This proves the separate
size-five upper bound and shows *why* passing the individual
tests is weaker: the cyclic vertex action can use a different
transport for each choice of \(t\).

The construction compares the joint action, distinct from
[the common skew-palette count](https://github.com/eliottcassidy2000/math/commit/adbe61fc6c60b047709975409723c42d911f8c94)
on a single torsion module or the unrelated good-prime
Frobenius-fixed palette counts. It is over the actual bad-place
field but not an extension over its valuation ring: the two
vertex schemes are ramified. Asking how to store this descent
after taking integral models is a separate test, not settled
by the finite étale calculation.

## 4. What has to survive the special fiber

The same visible chart cannot be implemented using a vertex
scheme finite étale over \(\mathbb Z_{11}\) itself. In such a
scheme inertia acts trivially on all vertices. In the endpoint
palettes a nontrivial inertia element shifts both \(X_i\) by
a nonzero multiple of \(Y_i\). That shift cannot be removed by
a vertex-origin change, since the \(Y_i\) are nonzero in \(W_n\).
This obstruction holds at all sizes for this unramified implementation.

There is an explicit integral **tame root-stack** implementation.
Put \(R=\mathbb Z_{11}\), \(\pi=11\), write \(q_i=\pi u_i\),
and use the stack
\[
 \mathcal X=[\operatorname{Spec}R[s]/(s^5-\pi)\ /\ \mu_5],
\]
where a fifth root \(\epsilon\) acts by \(s\mapsto\epsilon s\).
On its atlas, \(z_i^5=u_i\) is finite étale:
\(z_i\) is a unit and \(5z_i^4\) is invertible.
Give it the simultaneous action \(z_i\mapsto\epsilon^{-1}z_i\).
The descended cover is a finite étale \(\mu_5\)-torsor
on \(\mathcal X\) (finite étaleness is verified on the atlas)
and generically \(x_i=sz_i\) satisfies \(x_i^5=q_i\).
Associate the two-coordinate palette to this torsor by the
shear action of \(\mu_5\cong\mathbb F_5\), using the same
choice of generator as in the Tate frame. The generic
palette is precisely the corresponding \(E_i[5]\).
The two torsors supply the two vertex blocks; the raw edge
rule above is equivariant for their independent cyclic
actions and therefore gives an integral chart on \(\mathcal X\).

On the special-fiber gerbe, the root-stack inertia still acts on
both blocks, so the marked information is not collapsed to the
unramified scheme. Meanwhile \((z_1/z_3)^5=\zeta\).
Arithmetic residue Frobenius raises units there to their
eleventh powers, hence multiplies the ratio by
\((z_1/z_3)^{10}=\zeta^2\). This is the same relative
shift \(2\) as on the generic fiber. The tame stack gives
a concrete good-to-special-fiber comparison at this one bad place,
not an absolute shtuka or a construction across all primes.

## Replay

The check covers the construction for \(p=3,5,7\) and \(1\le d\le3\).
It verifies visibility and all 593 translation tuples against
570,097 ordered-edge palette comparisons.

~~~javascript
let cases=0,tests=0;
for(const p of [3,5,7])for(let d=1;d<=3;d++){
 const N=p*d+(p===3&&d===1?1:0),mod=x=>(x%p+p)%p;
 const idx=(i,j)=>i*N+j;
 const xs=[],ys=[];
 for(let k=0;k<d;k++){
  const x=new Int16Array(N*N),y=new Int16Array(N*N);
  for(let a=0;a<p;a++){
   const i=p*k+a,j=p*k+(a+1)%p;
   // Color of step i -> i+1 is (a,1).
   x[idx(i,j)]=a;x[idx(j,i)]=mod(-a);
   y[idx(i,j)]=1;y[idx(j,i)]=p-1;
  }
  let q=0; for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let l=j+1;l<N;l++)if((y[idx(i,j)]+y[idx(j,l)]+y[idx(l,i)])%p)q=1;
  if(!q)throw Error("transverse coordinate is gauge-trivial");
  xs.push(x);ys.push(y);
 }
 for(let m=0;m<p**d;m++){
  let t=[],z=m;for(let k=0;k<d;k++){t.push(z%p);z=(z/p)|0;}
  const s=Array.from({length:N},(_,i)=>{const k=(i/p)|0;return k===d?i:p*k+(i%p+t[k])%p;});
  for(let k=0;k<d;k++)for(let i=0;i<N;i++)for(let j=0;j<N;j++){
   if(xs[k][idx(s[i],s[j])]!==mod(xs[k][idx(i,j)]+t[k]*ys[k][idx(i,j)])
      ||ys[k][idx(s[i],s[j])]!==ys[k][idx(i,j)])throw Error("transport");
   tests++;
  }
  cases++;
 }
}
console.log({cases,tests});
~~~

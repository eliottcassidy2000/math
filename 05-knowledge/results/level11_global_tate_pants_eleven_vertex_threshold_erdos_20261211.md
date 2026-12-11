---
status: PROVED
scope: A common finite arithmetic coefficient tower over a tame root stack, with sharp global visible sizes for level 11; no absolute shtuka construction
date: 2026-12-11
---

# Global level-11 descent needs eleven vertices

At the bad place alone, the [relative additive chart](https://github.com/eliottcassidy2000/math/commit/85111c5fa1471a8036004945eefb6c2696004dd7)
can retain both transverse endpoint colors on ten vertices.
Over \(\mathbb Q\), with the same visibility condition, the
minimum is **eleven**, even without a marked root. The two
endpoints separately first appear at **seven** vertices for
\(11.a1\) and **five** for \(11.a3\). The difference comes
from the nontrivial cyclotomic unit action, not from a larger
bad-place inertia group.

The \(5^r\)-torsion modules of the three curves also give one
common integral tower of finite étale coefficients: at depth \(r\)
the base is the \(5^r\)-th root stack of the divisor 11 on
\(\operatorname{Spec}\mathbb Z[1/5]\). No lower tame root
index suffices unless divisible by \(5^r\).
This retains actual good-prime Frobenius data and the
bad-place gerbe in the same finite object. It is not an
absolute shtuka.

## 1. The global image has opposite cyclotomic weights

Write \(E_i=11.ai\), in [LMFDB convention](https://www.lmfdb.org/EllipticCurve/Q/11/a/).
Use the 5-isogenies \(E_1\to E_2\leftarrow E_3\).
At 11 both endpoint kernels are the canonical cyclic line
in the Tate description: the maps of Tate curves are
\(z\mapsto z^5\). The endpoint \(E_3\) has rational
5-torsion, and its line is the only locally fixed line
because the local mod-five image is a nontrivial shear.
Therefore this kernel is the rational line globally.
Its dual kernel on \(E_2\) has cyclotomic character by
the Weil pairing. \(E_2\) has a rational 5-point too,
so \(E_2[5]\) is the sum of the trivial and cyclotomic
lines, which are distinct. The dual kernel from \(E_2\)
to \(E_1\) must be the trivial line: if it were the
cyclotomic line, the quotient would be \(E_3\).
For the 5-isogeny chain and finer arithmetic context
see [Fisher's level-11 study](https://www.dpmms.cam.ac.uk/~taf1000/papers/abl11.pdf).

Let \(V_i=E_i[5]\) for \(i=1,3\), and let
\(\chi\) be the mod-five cyclotomic character. In frames
preserving the kernel lines the joint matrices have the form
\[
 V_1:\begin{pmatrix}\chi&b_1\\0&1\end{pmatrix},
 \qquad
 V_3:\begin{pmatrix}1&b_3\\0&\chi\end{pmatrix}.
\]
The [joint local Tate image at 11](https://github.com/eliottcassidy2000/math/commit/4693d1729851c76dfa741ed17b804d56ebc588e6)
already gives all 25 translation pairs with \(\chi=1\).
Globally \(\chi\) is surjective, so every allowable
pair of matrices occurs. In particular the joint image
has order 100; conjugation by \(\chi=-1\) inverts the
entire two-dimensional translation subgroup.
The argument does not infer joint surjectivity from
two separate endpoint images.

## 2. A lower bound even after forgetting vertex origins

A color is a skew edge cochain. Mod out by vertex-origin
coboundaries and then by vertex relabelings. For the endpoint
\(V_i\), visibility means the projected class \(Y_i\) in the
one-dimensional quotient palette is nonzero in graph
cohomology. Equivalently some triangle has nonzero projected
charge. For \(V_1\) that quotient palette has trivial
Galois action. A jointly descended unpointed class is
a relabeling orbit of labeled gauge classes invariant under
the whole global image.

First consider the joint problem. The translation group
\(U=\mathbb F_5^2\) acts freely on every labeled class in
a visible orbit: each nonzero shift changes some \(X_i\)
by a nonzero multiple of \(Y_i\). Thus the relabeling orbit
size is divisible by 25. This excludes \(n<10\).
At \(n=10\), suppose such an orbit exists. Fix a labeled
gauge class \(c\), and consider the stabilizer \(H\) of \(c\)
in \(S_{10}\times G\), where \(G\) is the joint coefficient
group. Its projection \(\theta\) to \(G\) is surjective.
Its kernel is the vertex stabilizer and has order prime to
5, since the relabeling orbit is divisible by 25 and
\(v_5(10!)=2\). A Sylow 5-subgroup \(P\) of
\(\theta^{-1}(U)\) maps isomorphically to \(U\), and also
injects into \(S_{10}\) by freeness of the shifts.

The permutation action of \(P\) must have two orbits of size
5 with distinct stabilizer lines, since a group of order
25 cannot act faithfully on a single orbit of size 5 and
the remaining vertices as singletons. Choose the usual
affine coordinates on both blocks. By Sylow conjugacy in
the normal subgroup \(\theta^{-1}(U)\), every coset modulo
that subgroup has a representative normalizing \(P\).
Take one with \(\chi=-1\). It inverts \(P\), preserves
both distinct stabilizer lines, and acts on each block by
an affine reflection \(a\mapsto -a+c\).

The scalar cochain class \(Y_1\) is invariant under these
vertex actions because its coefficient character is trivial.
Here is why it must vanish. When a rotation moves the first
block and fixes the second pointwise, the coboundary witnessing
invariance has constant potential on the second block:
the edge labels there did not change. It follows that the
difference of any two rows of the cross-edge matrix is
constant, by transitivity of the first-block rotations.
Thus the cross matrix is a row term plus a column term.
Eliminate it by a coboundary. Any further coboundary with
zero cross-edge entries has constant potential on the entire
graph, hence vanishes. Now the within-block cochains are
literally rotation invariant. An affine reflection negates
a rotation-invariant skew cochain, so reflection invariance
forces both raw cochains to be zero in odd characteristic.
This contradicts \(Y_1\ne0\). In particular the local size
ten cannot be globalized, even by using a nontrivial gauge.

For \(V_1\) alone, replace \(U\) by its one-dimensional
translation group. The same free-action argument excludes
\(n<5\). At \(n=6\) the Sylow argument gives one orbit of
size 5 and one singleton; the identical cross-edge argument
works with the singleton as the second block. At \(n=5\)
there is no cross matrix. Let \(\tau\) be the 5-cycle and
write \((\tau-1)y=\delta f\) for an invariant gauge class.
The obstruction \(\sum f\in\mathbb F_5\) is independent of
the choice of \(f\) modulo constants and of the choice of
\(y\) modulo coboundaries. Reflection changes its sign
since \(R\tau R^{-1}=\tau^{-1}\). Reflection invariance of
the class therefore makes the sum zero. On a 5-cycle the
image of \(\tau-1\) on potentials is exactly the zero-sum
space; a gauge change makes \(y\) literally rotation invariant.
Reflection then negates its class. As 2 is invertible, the
class is zero. Thus \(V_1\) needs at least seven vertices.
For \(V_3\) alone the translation divisibility gives at
least five.

## 3. Exact global witnesses

Let \(A,B\) be the sets of five transverse lines in \(V_1,V_3\),
respectively. Write slope coordinates \(a,b\) using vectors
\((a,1),(b,1)\). Under the joint image the slopes transform as
\[
 a\mapsto\chi a+b_1,\qquad b\mapsto (b+b_3)/\chi.
\]
On \(B\) put the skew \(V_3\)-color
\[
 c_{bb'}=\frac{1}{b'-b}\left(\frac{b+b'}2,1\right)
 \quad(b\ne b').
\]
The inverse difference acquires exactly the factor \(\chi\)
that the vector normalization removes, so this is equivariant.
Its quotient triangle charge on \(0,1,2\) is \(4\) modulo 5.
Thus the five-vertex \(V_3\) bound is attained. A fixed root
can be added with all incident colors zero; six is first with
a root by applying the translation divisibility to \(S_{n-1}\).

For \(V_1\) on seven vertices, use \(A\) and two rational
vertices \(l,r\). The only nonzero colors are \(l\to a\)
colored by \((a,1)\), and their reverses. The class is visible
on \(l,a,r\), and the vector \((a,1)\) transforms exactly as
the target slope. Either rational vertex can be marked.

For the joint eleven-vertex witness use \(A\sqcup B\sqcup\{r\}\).
Keep the \(V_3\) color on \(B\), and put \(V_1\)-color
\((a,1)\) on every edge \(b\to a\), with all other \(V_1\)
forward colors zero and skew reverse. The fixed vertex \(r\)
gives the triangle with nonzero \(V_1\) charge. This gives a
single effective Galois action with both channels visible,
already on raw cochains. The lower bound in Section 2 applies
whether or not the root is retained.

## 4. One integral coefficient tower (away from 5)

Let \(S=\operatorname{Spec}\mathbb Z[1/5]\), let \(D=(11)\)
and let \(S_r=\sqrt[5^r]{(S,D)}\). Away from \(D\) all the
curves have good reduction and \(5^r\)-torsion is finite étale.
At \(D\), Tate uniformization describes the inertia action as
the cyclotomic line (unramified here) and a shear from a
\(5^r\)-th root of \(q_i\).
Over the maximal unramified local extension the unit part of
\(q_i\) has a \(5^r\)-th root, by Hensel. Hence the inertia
image has order \(5^r/\gcd(5^r,v_{11}(q_i))\), exactly
\(5^r\) at either endpoint. This is tame since \(11\ne5\).

By tame Abhyankar descent on a root stack, a finite étale
cover on \(S-D\) extends over the \(e\)-th root stack at
\(D\) precisely when its tame inertia order divides \(e\).
In this case the local statement follows directly by adjoining
an \(e\)-th root of the uniformizer on the atlas: the remaining
root of a unit is finite étale whenever the inertia order
divides \(e\); a smaller index leaves the indicated
nontrivial shear on the atlas. Normalization on the regular
atlas and its uniqueness give the global gluing with the
finite étale covers on \(S-D\). Equivalently use the
[root-stack construction](https://stacks.math.columbia.edu/tag/04V8)
and the local tame descent just described.
The level \(r+1\) root stack maps to \(S_r\); reduction and
inclusion on torsion extend along these maps by uniqueness
of finite étale descent. Consequently all the coefficients
come from the same compatible integral tower away from 5,
with the least tame index \(5^r\) for the endpoint pair.
The global eleven-vertex witness extends over \(S_1\) by
functoriality: transverse lines and the raw color formula
are equivariant finite constructions in these local systems.
At 11 its restriction is a visible chart, while the smaller
local ten-vertex witness cannot have an equivariant global
generic fiber with both endpoint channels visible.

## Replay

The replay row-reduces the gauge invariance equations for
sizes five, six, and ten, checking that the rotation-fixed
dimensions are 2, 2, and 4 and all reflection-even dimensions
are zero. It separately checks the raw eleven-vertex construction
on all 100 joint Galois image elements and 12,100 ordered edges.

~~~javascript
const p=5,mod=x=>(x%p+p)%p;
let gauge=[];
for(const n of [5,6,10]){
 const pairs=[];for(let i=1;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 const E=(v,a,b,t)=>{if(a===0||b===0||a===b)return;if(a>b){[a,b]=[b,a];t=-t;}v[pairs.findIndex(([i,j])=>i===a&&j===b)]+=t;};
 const rows=s=>pairs.map(([i,j])=>{let v=pairs.map(()=>0);E(v,s[0],s[i],1);E(v,s[i],s[j],1);E(v,s[j],s[0],1);E(v,i,j,-1);return v.map(mod);});
 const rot=A=>Array.from({length:n},(_,i)=>i>=A&&i<A+5?A+mod(i-A+1):i);
 const inv=Array.from({length:n},(_,i)=>n===6&&i===5?i:5*((i/5)|0)+mod(-i));
 const P=rows(rot(0));if(n===10)P.push(...rows(rot(5)));
 function rank(R){R=R.map(v=>[...v]);let r=0;for(let i=0;i<pairs.length;i++){const a=R.findIndex((w,j)=>j>=r&&w[i]);if(a<0)continue;[R[a],R[r]]=[R[r],R[a]];
 const u=[1,2,3,4].find(x=>mod(x*R[r][i])===1); R[r]=R[r].map(t=>mod(u*t));
 for(let j=r+1;j<R.length;j++){const z=R[j][i];if(z)R[j]=R[j].map((v,k)=>mod(v-z*R[r][k]));}r++;}return r;}
 let d=pairs.length-rank(P),plus=pairs.length-rank([...P,...rows(inv)]);if(plus)throw Error("unexpected plus class");gauge.push([n,d,plus]);
}
let checks=0;
const inv=x=>[1,2,3,4].find(a=>mod(a*x)===1);
const A=i=>i<5,B=i=>i>=5&&i<10,idx=i=>i%5;
function C(i,j){
 if(B(i)&&A(j))return [idx(j),1,0,0];
 if(A(i)&&B(j))return [mod(-idx(i)),4,0,0];
 if(B(i)&&B(j)&&i!==j){const r=inv(mod(j-i));return [0,0,mod(r*3*(i+j)),r];}
 return [0,0,0,0];
}
for(let t=1;t<5;t++)for(let b=0;b<5;b++)for(let c=0;c<5;c++){
 const s=i=>A(i)?mod(t*i+b):B(i)?5+mod(inv(t)*(i+c)):i;
 for(let i=0;i<=10;i++)for(let j=0;j<=10;j++){const [x,y,u,v]=C(i,j),D=[mod(t*x+b*y),y,mod(u+c*v),mod(t*v)];
 if(String(D)!==String(C(s(i),s(j))))throw Error("global cochain");checks++;}
}
console.log({gauge,checks});
~~~

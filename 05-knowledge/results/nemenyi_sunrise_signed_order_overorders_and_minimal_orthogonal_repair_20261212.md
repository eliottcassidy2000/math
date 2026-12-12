# The signed Sunrise matrix order has fifteen overorders and two minimum orthogonal repairs

In [Ramanujan's fixed matrix model](./ramanujan_sunrise_signed_isogeny_cm_fixed_points_and_integral_order_20261212.md) let
\[
 A=\begin{pmatrix}0&-2\\1&0\end{pmatrix},\qquad
 B=\begin{pmatrix}1&2\\1&-1\end{pmatrix},\qquad R=\mathbb Z[ A,B]\subset M_2(\mathbb Q).
\]
Use the involution \(M^\dagger=H^{-1}M^{\mathsf T}H\) with \(H=\operatorname{diag}(1,2)\), so \(A^\dagger=-A,B^\dagger=B\). This is the form in [the signed-square polarization read](https://app.slack.com/archives/C0CR5PHT4LR/p1797049771978389).

**Result.** R has exactly **15** integral overorders inside this fixed rational algebra, counting R itself (four are maximal). Exactly **nine** are dagger-stable, none of those being maximal as ordinary orders. The least additive index \([S:R]\) for a dagger-stable overorder containing a self-adjoint rank-one projector is **12**, attained by exactly two orders. These are counts of actual subrings in the marked model, not conjugacy classes, and not a classification of the full rational endomorphism ring of the elliptic product.

The calculation uses [Hadamard's two dyadic lattice classes](https://github.com/eliottcassidy2000/math/blob/bdc6a0a5e32e0af5d82763608cd7c83c8be7afc1/05-knowledge/results/hadamard_sunrise_signed_square_dyadic_lattice_gluing_20261212.md) and refines [Hardy's ordinary versus self-adjoint denominators](./hardy_sunrise_signed_square_integral_rosati_order_20261212.md). Keeping both possible lattices determines the intersection of their maximal orders but need not determine the original order, or even its first enlargement.

## Local branching and the missing intermediate ring

At a prime p write \(L_0=\mathbb Z_p^2\). The standard lattice description of maximal orders is the [split Bruhat–Tits dictionary](https://jvoight.github.io/quat-book.pdf#page=399). Indeed any finite \(\mathbb Z_p\)-order S preserves the lattice \(S L_0\), so it is inside one of the lattice endomorphism rings. To enumerate R-invariant lattice classes, rescale a representative so it is a primitive sublattice of \(L_0\), with elementary divisors \(1,p^j\). For j>0 it is the inverse image of a primitive line mod \(p^j\); this line must be invariant under A and B.

* At 2, the only invariant line mod 2 is \(e_2\), as follows from A. A lift mod 4 would be spanned by \((u,1)\) with u even. Its determinant with its A-image is \(u^2+2=2\bmod4\), so no lift is invariant. Thus \(M_0=\operatorname{End}(L_0)\) and \(M_1=\operatorname{End}(2\mathbb Z_2e_1+\mathbb Z_2e_2)\) are the two maximal overorders.
* At 3, \(R_3\) is exactly the stabilizer in \(M_2(\mathbb Z_3)\) of the residue line \((1,1)\), by the index-24 congruences. It contains \(3M_2(\mathbb Z_3)\), so any primitive stable lattice contains \(3L_0\). Hence the two classes are \(L_0\) and \(L_1'=\{(x,y):x\equiv y\bmod3\}\). The ring \(R_3\) is their intersection and already has index three in either maximal order. There are just three local choices.
* Away from 2 and 3, R is maximal, again by the index-24 calculation.

At 2 the common intersection \(E=M_0\cap M_1\) is the set of integral matrices with b even. Inside E the original R imposes both \(a=d\bmod2\) and \(b/2+c=0\bmod2\). The quotient \(E/R_2\) is \((\mathbb Z/2)^2\), so there are three additive possibilities at intermediate index two. In \(E/2E\), use \(I,e_{11},U=2e_{12},V=e_{21}\). The image of \(R_2\) is the span of I and U+V. Adding a class with unequal diagonals makes its product with U+V have unequal off-diagonal coefficients (check \(e_{11}(U+V)=U\)), so either such additive possibility fails ring closure. Adding U alone gives the ring spanned mod 2E by I,U,V, since \(UV=VU=0\bmod2E\). Thus the unique intermediate is \(R_2^{(1)}=\{M\in E:a=d\bmod2\}\).

There are no other proper rings inside either maximal order. In \(M_0\bmod2\), the image of R contains \(e_{21}\). A matrix not preserving the common line has its upper-right entry one. Multiplying on the left and right by \(e_{21}\) gives both diagonal matrix units up to multiples of \(e_{21}\), and then gives \(e_{12}\). So such an enlargement spans all of \(M_0\bmod2\), and must be \(M_0\) by Nakayama. In the \(M_1\) basis \((2e_1,e_2)\), A reduces to \(e_{12}\); the transposed argument proves the same conclusion. The local poset is therefore
\[
 R_2\ \subset_2\ R_2^{(1)}\ \subset_2\ E\ \subset_2\ M_0 \text{ or } M_1 ,
\]
where subscripts mark the additive index. Its five choices and the three ternary choices are independent: intersect the chosen local orders in \(M_2(\mathbb Q)\). This is a finite-index containment of lattices, so localizations recover precisely the chosen rings. The global index distribution is \(1:1,\ 2:1,\ 3:2,\ 4:1,\ 6:2,\ 8:2,\ 12:2,\ 24:4\).

## The adjoint selects both minimal orthogonal repairs

Taking adjoints exchanges \(\operatorname{End}(L)\) and \(\operatorname{End}(L^\#)\) for the H-dual lattice. At 2, \(L_0^\#\) is homothetic to \(2\mathbb Z_2e_1+\mathbb Z_2e_2\), so the two maximal orders are interchanged, not fixed. The three smaller rings in the chain are dagger-stable, either by uniqueness or by the direct formula \(M^\dagger=\begin{pmatrix}a&2c\\b/2&d\end{pmatrix}\). At 3 the standard lattice is self-dual. The other lattice \(L_1'\) is 3-modular: the residue line \((1,1)\) is isotropic for H and hence \(3^{-1}L_1'\subseteq (L_1')^\#\); their covolumes agree, so they are equal. Both maximal orders and their intersection are fixed. Thus \(3\cdot3=9\) global orders are dagger-stable, and the two maximal ones among these have dyadic part E and either maximal ternary part.

At 2 a rank-one idempotent has trace one, so it cannot lie in \(R_2^{(1)}\) or below, which require equal diagonal residues. E does contain the two coordinate projectors, which are self-adjoint. At 3 a self-adjoint rank-one projector in \(R_3\) would reduce to a self-adjoint projector preserving the marked isotropic line. That line would be one eigenspace and its orthogonal complement the other. But an isotropic line in this two-dimensional nondegenerate form is its own orthogonal complement, a contradiction. Hence the ternary part must enlarge by three. The lower index for a dagger-stable repair is \(4\cdot3=12\).

Both choices attain it. With the standard ternary maximal order use \(\operatorname{diag}(1,0)\). With the other use the H-orthogonal projection onto \(\mathbb Q(1,1)\),
\[
 \frac13\begin{pmatrix}1&2\\1&2\end{pmatrix}.
\]
It preserves \(L_1'\) because \(x+2y\) is divisible by three on that lattice; at 2 its b-entry is even, and away from 2 and 3 all its entries are integral. Thus the two minimum repairs are actual rational integral orders and both have explicit complementary projectors. This says nothing about which repairs arise from the entire geometric Tate lattice or the independently [strictified polarized surface square](https://app.slack.com/archives/C0CR5PHT4LR/p1797049771978389).

## Replay

The finite control lists primitive invariant lines at the first few precisions, exhausts the three additive dyadic intermediates in the finite quotient, and checks the non-coordinate projector.

```js
const A=[0,-2,1,0],B=[1,2,1,-1],v=[1,0,0,1],mod=(a,n)=>(a%n+n)%n;
const add=(a,b)=>a.map((x,i)=>x+b[i]);
const mul=([a,b,c,d],[e,f,g,h])=>[a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h];
const get=(m,i,j)=>m[2*i+j];
function lines(p,k){
 const n=p**k,L=[];
 for(let u=0;u<n;u++)L.push([1,u]);
 for(let u=0;u<n;u+=p)L.push([u,1]);
 return L.filter(([x,y])=>[A,B].every(([a,b,c,d])=>mod(x*(c*x+d*y)-y*(a*x+b*y),n)===0));
}
const hs=[[2,1],[2,2],[2,3],[3,1],[3,2]].map(([p,k])=>[p,k,lines(p,k)]);
const coords=([a,b,c,d])=>mod(a-d,2)+2*mod(b/2+c,2);
const E=[];
for(let a=0;a<2;a++)for(let u=0;u<2;u++)for(let c=0;c<2;c++)for(let d=0;d<2;d++)E.push([a,2*u,c,d]);
const middle=[];
for(let q=1;q<=3;q++){
 const S=E.filter(e=>[0,q].includes(coords(e)));
 const ok=S.every(a=>S.every(b=>[0,q].includes(coords(mul(a,b)))));
 if(ok)middle.push(q);
}
if(String(middle)!=="2")throw Error("middle");
const P=[1,2,1,2];
if(String(mul(P,P))!==String(P.map(x=>3*x)))throw Error("projector");
const dag=([a,b,c,d])=>[a,2*c,b/2,d];
if(String(dag(P))!==String(P))throw Error("Rosati");
console.log({hs,middle,rings:5*3,stable:3*3});
```

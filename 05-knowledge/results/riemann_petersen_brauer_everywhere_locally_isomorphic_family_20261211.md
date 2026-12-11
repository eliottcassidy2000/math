# The Petersen trade can be invisible at every place over \(\mathbb Q\)

December 11, 2026. In the [first explicit Petersen field](riemann_petersen_brauer_unique_ramified_local_place_20261211.md), place 17 saw the triangular \(S_3\) seam. It is possible to remove *all* local detectors without enlarging the eleven marks or changing the base field. This gives infinitely many explicit degree-eleven finite étale comparisons that are locally isomorphic at every place of \(\mathbb Q\), globally nonisomorphic, and still carry the same coefficient-prime \(3^5\) integral comparison index. This is local equivalence of **products of fields**, not a claim about a pair of degree-eleven fields. See [Locally Equivalent Correspondences](https://www.numdam.org/articles/10.5802/aif.3088/) for the broader number-field setting.

## An explicit infinite family with no triangular decomposition group

Take \(t\equiv1\bmod70\), \(B=5t^2-1\), and
\[
                  f_t(x)=x^5+5Bx+4B .
\]
The trinomial discriminant is
\[
  \operatorname{disc} f_t=2^8 5^6 B^4 t^2=(16\cdot125\,B^2t)^2.
\]
At 5, \(f_t\bmod5=(x+1)^5\) and \(f_t(-1)=-5t^2\), of valuation one. So \(f_t(x-1)\) is Eisenstein and \(f_t\) is irreducible. At 7 it agrees with \(x^5+20x+16\), factoring as \((x-4)(x-5)(x^3+2x^2+5x+5)\) with irreducible cubic, as in [Conrad's example](https://kconrad.math.uconn.edu/blurbs/galoistheory/galoisapp.pdf#page=18). Square discriminant places the group in \(A_5\); transitivity and that factorization give orders five and three, hence the full group.

The possible ramified places are 2, 5, and divisors of \(Bt\). None has a decomposition group \(S_3\):

- **At 2**, \(v_2(B)=2\) since \(t\) is odd. The Newton polygon has a length-one segment of slope \(-2\) and a length-four segment of slope \(-1/2\). The unique root of valuation two is fixed by the entire local Galois group, which therefore lies in \(A_4\).
- **At 5**, Eisenstein gives ramification divisible by five in the splitting field. Wild inertia is a nontrivial normal 5-subgroup of the decomposition group, hence its \(C_5\) places the full group in \(D_5=N_{A_5}(C_5)\).
- **For odd \(p\ne5\) dividing \(B\)**, let \(h=v_p(B)\). The one Newton slope is \(-h/5\). If \(5\nmid h\), ramification is divisible by five; here \(p\ne3\) because \(5t^2-1\) cannot vanish mod 3. Tame inertia is therefore cyclic of order five and the group lies in \(D_5\). If \(5\mid h\), rescale \(x=p^{h/5}y\); the normalized polynomial reduces to \(y^5+4B/p^h\), squarefree because \(p\ne5\). The local extension is then unramified.
- **For odd \(p\ne5\) dividing \(t\)**, one has \(B=-1\bmod p\). The reduction has no root of multiplicity at least three, since its second derivative is \(20x^3\) and \(x=0\) is not a root. If the local decomposition group were \(S_3\), its inertia would have to be \(C_3\): inertia is normal with cyclic quotient and is an extension of cyclic tame inertia by a normal \(p\)-group, which also excludes full \(S_3\). The order-three orbit would force a triple root after reduction over the algebraic closure of the residue field, a contradiction.

Every finite local decomposition group is solvable, by the wild-inertia, tame-inertia and cyclic-residue filtration, so none is full \(A_5\). The maximal proper subgroup types are \(A_4,D_5,S_3\); hence in the family all actual local groups lie in an \(A_4\) or \(D_5\). This includes every cyclic group, and at infinity the group is cyclic. For reference the inertia facts follow the usual [local-field filtration](https://math.berkeley.edu/~apaulin/NumberTheoryNotes.pdf).

To see that infinitely many distinct splitting fields occur, start with a finite list already constructed and all their ramified primes other than 2 and 5. None of these is 7. Pick a large \(t_0\equiv1\bmod70\) divisible by all those primes. The odd part of \(5t_0^2-1\) has a prime divisor \(p\) not in the list and not 5 or 7. Preserve all prior congruences and the root modulo \(p\), but pick a lift modulo \(p^2\) making \(v_p(B)=1\), possible because \(10t_0\not\equiv0\bmod p\). The new splitting field is ramified at \(p\), so is distinct from all earlier ones.

## Why the two packets agree locally but not globally

Use \(X=1+\text{ten Petersen duads}\), \(Y=\text{five cubes}+\text{six axes}\). On \(A_4\) both are \(1+4+6\), with nontrivial stabilizers \(C_3\) and \(C_2\) respectively. On \(D_5\) both are \(1+5+5\): the two duad rails are invariant, a cube orbit is regular for the rotations, and the rotations fix their own axis and act transitively on the other five. Every orbit of size five has a reflection stabilizer and all these stabilizers are conjugate. Thus the local **sets**, not just their characters, are isomorphic at every place. Globally their respective orbit sizes \(1+10\) and \(5+6\) distinguish them as \(A_5\)-sets and hence as étale algebras. The \(\mathbb Z_3[A_5]\) comparison index remains exactly \(3^5\) by the [integral incidence calculation](https://github.com/eliottcassidy2000/math/commit/466d25f7fca7b5d118ef738a6f51b4d38aebaecd), but at every place the local restricted lattices have index one. That contrast is intrinsic to the global common frame. The [two- and three-probe tests](https://github.com/eliottcassidy2000/math/commit/a888898aff2820d930dccf646dcc70238fea9fa8) still distinguish the packets once the relative group action is retained.

At \(t=1\) one can write actual polynomial equations. Order the roots of \(f_1\) with Vandermonde \(+32000\); the duad pair-sum polynomial and the even-pentagon neighbor-product polynomial are
\[
\begin{split}
 d(x)&=x^{10}-60x^6-176x^5-1600x^2+1280x-256,\\
 b(x)&=x^6-100x^4+6000x^2-32000x+40000 .
\end{split}
\]
The two locally indistinguishable but globally nonisomorphic algebras are defined by \(x\,d(x)\) and \((x^5+20x+16)b(x)\). For an exact replay, the following ordered complete split-prime rows have Vandermonde \(+32000\) in their residue fields:
\[
\begin{array}{c|rrrrr}
887&86&239&376&490&583\\
1657&147&180&361&990&1636\\
1699&198&201&269&420&611\\
2267&703&1249&1445&1511&1893
\end{array}
\]
Multiply factors for the ten pair sums or the six even unoriented pentagon sums; the product of the moduli \(5660972266447\) exceeds twice the coefficient bound \(\max(7^{10},46^6)\) since every root has absolute value \(<3\). Both respective sums are all distinct mod 887. This verifies the resolvents and their exact stabilizers via CRT.

So even individually **complete** local étale packets, not only their Euler factors, can miss the specified 3→5 simultaneous mark. This is a concrete finite comparison test, not an absolute shtuka or an identification of crystalline Hodge lines.
